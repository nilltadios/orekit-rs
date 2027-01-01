package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Function;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.DataSource;
import org.orekit.files.general.*;
import org.orekit.files.sp3.*;
import org.orekit.frames.*;
import org.orekit.gnss.IGSUtils;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustEphemerisFile.Target;
import org.orekit.rust.RustMadeFiles.Segment;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares ephemerides that are made of known states ({@code OrekitEphemerisFile}, {@code OrekitAttitudeEphemerisFile}) with Orekit bit for bit, and what can be made of SP3 files: the same files in other frames
 * and written again, models of their clocks, their headers, and the files that {@code NsgfV00Filter} changes.
 */
public final class MadeFilesParity {
    static final SplittableRandom r = Seeds.random(23);
    static AbsoluteDate START;
    static long compared, differ;
    static int failures;

    static void same(String what, Object java, Object rust) {
        compared++;
        if (!Objects.equals(java, rust) && differ++ < 3) System.out.println("  " + what + ": Orekit " + shortened(java) + ", Rust " + shortened(rust));
    }

    static String shortened(Object o) { String s = String.valueOf(o); return s.length() > 300 ? s.substring(0, 300) + "..." : s; }

    static void same(String what, double[] java, double[] rust) {
        for (int i = 0; i < java.length; i++) {
            compared++;
            if (Double.doubleToLongBits(java[i]) != Double.doubleToLongBits(rust[i]) && differ++ < 3) System.out.println("  " + what + ", value " + i + ": Orekit " + java[i] + ", Rust " + rust[i]);
        }
    }

    static void report(String what) {
        if (differ != 0 || compared == 0) failures++;
        System.out.printf("%s %s: %,d values, %,d differ%n", differ == 0 && compared > 0 ? "PASS" : "FAIL", what, compared, differ);
        compared = differ = 0;
    }

    static double[] nothing(int n) { double[] x = new double[n]; Arrays.fill(x, Double.NaN); return x; }

    static double u(double a, double b) { return a + (b - a) * r.nextDouble(); }

    static List<Long> pair(AbsoluteDate d) { return d == null ? null : List.of(d.getSeconds(), d.getAttoSeconds()); }

    /** The segments of a file: some satellites, some of them made anew, with too few points for one interpolation now and then, and overlapping, equal or distant dates. */
    static List<Segment> plan() {
        List<Segment> all = new ArrayList<>();
        for (int n = r.nextInt(1, 7); n > 0; n--) all.add(new Segment(r.nextInt(3), r.nextInt(8) == 0, r.nextInt(12) == 0 ? r.nextInt(-1, 2) : r.nextInt(2, 6), r.nextInt(1, 4), r.nextInt(4)));
        return all;
    }

    static List<AbsoluteDate> times(int n) {
        double step = Math.pow(10, u(0, 2.5));
        AbsoluteDate first = START.shiftedBy(r.nextInt(4) * 600.0 + (r.nextInt(3) == 0 ? u(-500, 500) : 0));
        List<AbsoluteDate> all = new ArrayList<>();
        for (int i = 0; i < n; i++) all.add(first.shiftedBy(step * (i + (r.nextInt(3) == 0 ? 0.3 * r.nextDouble() : 0))));
        return all;
    }

    static List<AbsoluteDate> asked(List<List<AbsoluteDate>> times) {
        List<AbsoluteDate> all = new ArrayList<>();
        for (List<AbsoluteDate> t : times) for (AbsoluteDate d : List.of(t.getFirst(), t.getLast(), t.get(t.size() / 2))) all.addAll(List.of(d, d.shiftedBy(1e-18), d.shiftedBy(-1e-18), d.shiftedBy(u(-50, 50))));
        for (int i = 0; i < 10; i++) all.add(START.shiftedBy(u(-1000, 4000)));
        return all;
    }

    static SpacecraftState state(AbsoluteDate date, Frame frame, Attitude attitude) {
        Vector3D p = new Vector3D(u(-1e7, 1e7), u(-1e7, 1e7), u(-1e7, 1e7)), v = new Vector3D(u(-8e3, 8e3), u(-8e3, 8e3), u(-8e3, 8e3)), a = r.nextInt(3) == 0 ? Vector3D.ZERO : new Vector3D(u(-9, 9), u(-9, 9), u(-9, 9));
        var pv = new TimeStampedPVCoordinates(date, p, v, a);
        // most have an orbit, those in a frame that turns a place alone
        if (frame.isPseudoInertial() && r.nextBoolean()) { var orbit = new CartesianOrbit(pv, frame, Constants.EIGEN5C_EARTH_MU); return attitude == null ? new SpacecraftState(orbit) : new SpacecraftState(orbit, attitude); }
        var place = new AbsolutePVCoordinates(frame, pv);
        return attitude == null ? new SpacecraftState(place) : new SpacecraftState(place, attitude);
    }

    static void orbits(RustContext ctx, int passes) {
        CelestialBody earth = CelestialBodyFactory.getEarth();
        Frame[] frames = {FramesFactory.getGCRF(), FramesFactory.getEME2000(), GroundParity.teme, GroundParity.itrf};
        for (int k = 0; k < passes; k++) {
            List<Segment> plan = plan();
            var file = new OrekitEphemerisFile();
            Map<Integer, OrekitEphemerisFile.OrekitSatelliteEphemeris> satellites = new HashMap<>();
            List<List<TimeStampedPVCoordinates>> points = new ArrayList<>();
            List<List<AbsoluteDate>> times = new ArrayList<>();
            boolean refused = false;
            RuntimeException failure = null;
            for (Segment s : plan) {
                if (s.anew() || !satellites.containsKey(s.satellite())) satellites.put(s.satellite(), file.addSatellite("satellite " + s.satellite()));
                times.add(times(r.nextInt(1, 12)));
                List<SpacecraftState> states = times.getLast().stream().map(d -> state(d, frames[s.frame()], null)).toList();
                points.add(states.stream().map(SpacecraftState::getPVCoordinates).toList());
                try {
                    if (s.samples() == 2 && r.nextInt(3) == 0) satellites.get(s.satellite()).addNewSegment(states);
                    else if (r.nextBoolean()) satellites.get(s.satellite()).addNewSegment(states, s.samples());
                    else satellites.get(s.satellite()).addNewSegment(states, earth, s.samples());
                } catch (RuntimeException e) { refused = true; if (failure == null) failure = e; }
            }
            if (r.nextInt(30) == 0) { points.set(0, List.of()); try { satellites.get(plan.getFirst().satellite()).addNewSegment(List.of(), 2); } catch (RuntimeException e) { refused = true; failure = e; } }
            try (RustEphemerisFile rust = RustMadeFiles.orbits(ctx, plan, points); Arena arena = Arena.ofConfined()) {
                same("file " + k + " can be made", refused, false);
                if (refused) continue;
                same("satellites", file.getSatellites().keySet(), new HashSet<>(rust.satellites.stream().map(RustEphemerisFile.Satellite::id).toList()));
                List<AbsoluteDate> dates = asked(times);
                for (int i = 0; i < rust.satellites.size(); i++) {
                    var java = file.getSatellites().get(rust.satellites.get(i).id());
                    int[] numbers = rust.satellites.get(i).segments();
                    same("segments", java.getSegments().size(), numbers.length);
                    long[] span = RustMadeFiles.dates(rust, i);
                    same("span", List.of(pair(java.getStart()), pair(java.getStop())), List.of(List.of(span[0], span[1]), List.of(span[2], span[3])));
                    int number = i;
                    for (int j = 0; j < numbers.length; j++) {
                        var s = java.getSegments().get(j);
                        var g = rust.segments.get(numbers[j]);
                        same("segment", List.of(pair(s.getStart()), pair(s.getStop()), (long) s.getInterpolationSamples(), s.getAvailableDerivatives().getMaxOrder(), s.getCoordinates().size()),
                            List.of(List.of(g.start()[0], g.start()[1]), List.of(g.stop()[0], g.stop()[1]), g.samples(), g.derivatives(), g.points()));
                        int one = numbers[j];
                        if (!s.getFrame().isPseudoInertial()) {
                            // finding F474
                            boolean fails = false;
                            try { s.getPropagator(); } catch (RuntimeException e) { fails = true; }
                            same("a propagator in " + s.getFrame(), fails, true);
                            continue;
                        }
                        ask(arena, "segment", dates, s::getPropagator, s.getFrame(), true, (n, e, o) -> rust.segmentStates(one, Target.FILE, n, e, o));
                        for (Target t : List.of(Target.GCRF, Target.ITRF)) ask(arena, "segment in " + t, dates, s::getPropagator, t == Target.GCRF ? frames[0] : frames[3], false, (n, e, o) -> rust.segmentStates(one, t, n, e, o));
                    }
                    for (Target t : List.of(Target.GCRF, Target.ITRF)) if (java.getSegments().stream().allMatch(s -> s.getFrame().isPseudoInertial()))
                        ask(arena, "satellite in " + t, dates, java::getPropagator, t == Target.GCRF ? frames[0] : frames[3], false, (n, e, o) -> rust.states(number, t, n, e, o));
                }
            } catch (IOException e) { same("file " + k + " can be made", refused, true); error(failure); }
        }
        report("ephemerides made of states");
    }

    /** Both refused it: compares the errors. */
    static void error(RuntimeException java) { same("error", null, java == null ? null : RustErrors.difference(java, EphemerisFileParity.ctx, "", false)); }

    static void ask(Arena arena, String what, List<AbsoluteDate> dates, java.util.function.Supplier<BoundedPropagator> java, Frame to, boolean accelerations, EphemerisFileParity.Interpolation rust) {
        EphemerisFileParity.compared = EphemerisFileParity.differ = 0;
        EphemerisFileParity.interpolate(arena, what, dates, java, to, accelerations, rust);
        compared += EphemerisFileParity.compared;
        if (EphemerisFileParity.differ > 0 && differ == 0) System.out.println("  " + EphemerisFileParity.first);
        differ += EphemerisFileParity.differ;
    }

    static void attitudes(int passes) {
        Frame gcrf = FramesFactory.getGCRF();
        for (int k = 0; k < passes; k++) {
            List<Segment> plan = plan();
            var file = new OrekitAttitudeEphemerisFile();
            Map<Integer, OrekitAttitudeEphemerisFile.OrekitSatelliteAttitudeEphemeris> satellites = new HashMap<>();
            List<List<TimeStampedAngularCoordinates>> points = new ArrayList<>();
            List<List<AbsoluteDate>> times = new ArrayList<>();
            boolean refused = false;
            RuntimeException failure = null;
            for (Segment s : plan) {
                if (s.anew() || !satellites.containsKey(s.satellite())) satellites.put(s.satellite(), file.addSatellite("satellite " + s.satellite()));
                times.add(times(r.nextInt(1, 12)));
                Vector3D axis = new Vector3D(u(-1, 1), u(-1, 1), u(-1, 1));
                double rate = u(-0.01, 0.01);
                List<SpacecraftState> states = times.getLast().stream().map(d -> {
                    var turn = new TimeStampedAngularCoordinates(d, new Rotation(axis, rate * d.durationFrom(START), RotationConvention.FRAME_TRANSFORM), new Vector3D(rate, axis.normalize()), new Vector3D(u(-1e-5, 1e-5), u(-1e-5, 1e-5), 0));
                    return state(d, gcrf, new Attitude(gcrf, turn));
                }).toList();
                points.add(states.stream().map(x -> x.getAttitude().getOrientation()).toList());
                try { satellites.get(s.satellite()).addNewSegment(states, "LINEAR", s.samples(), AngularDerivativesFilter.values()[s.conditions() - 1]); } catch (RuntimeException e) { refused = true; if (failure == null) failure = e; }
            }
            List<AbsoluteDate> dates = asked(times);
            for (int satellite : satellites.keySet()) {
                long[] span = new long[4];
                double[][] got = RustMadeFiles.attitudes(plan, points, satellite, dates, span);
                same("attitudes " + k + " can be made", refused, got == null);
                if (refused && got == null) error(failure);
                if (refused || got == null) break;
                var java = satellites.get(satellite);
                same("span", List.of(pair(java.getStart()), pair(java.getStop())), List.of(List.of(span[0], span[1]), List.of(span[2], span[3])));
                BoundedAttitudeProvider law = null;
                try { law = java.getAttitudeProvider(); } catch (RuntimeException e) { /* too few attitudes in one of the segments: the port has those of the others */ }
                if (law == null) continue;
                for (int i = 0; i < dates.size(); i++) {
                    double[] want = nothing(10);
                    try { want = AttitudeParity.values(law.getAttitude(null, dates.get(i), gcrf).getOrientation()); } catch (RuntimeException e) { /* none */ }
                    same("attitude", want, got[i]);
                }
            }
        }
        report("attitudes made of states");
    }

    static String header(SP3 file, String name, String text) {
        StringBuilder out = new StringBuilder();
        if (file != null) {
            SP3Header h = file.getHeader();
            List<Object> all = new ArrayList<>(List.of(h.getVersion(), String.join("+", h.getDataUsed().stream().map(DataUsed::getKey).toList()), h.getOrbitTypeKey(), h.getOrbitParamsType().ordinal(), h.getAgency(), h.getGpsWeek(), hex(h.getSecondsOfWeek()),
                h.getModifiedJulianDay(), hex(h.getDayFraction()), hex(h.getEpochInterval()), h.getNumberOfEpochs(), h.getEpoch().getSeconds(), h.getEpoch().getAttoSeconds(), h.getType().getKey(), h.getTimeSystem().getKey(),
                hex(h.getPosVelBase()), hex(h.getClockBase()), h.getCoordinateSystem(), h.getFilter() == CartesianDerivativesFilter.USE_PV));
            out.append("\nheader");
            all.forEach(x -> out.append('|').append(x));
            h.getComments().forEach(c -> out.append("\ncomment|").append(c));
            for (String id : h.getSatIds()) out.append("\nsatellite|").append(id).append('|').append(hex(h.getAccuracy(id)));
        }
        DataSource source = new DataSource(name, () -> new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))), filtered = new NsgfV00Filter().filter(source);
        if (filtered != source) try (Reader reader = filtered.getOpener().openReaderOnce()) {
            StringWriter all = new StringWriter();
            reader.transferTo(all);
            out.append("\nfiltered|").append(filtered.getName()).append('|').append(all);
        } catch (IOException e) { throw new IllegalStateException(e); }
        return out.toString();
    }

    static String hex(double x) { return Double.isNaN(x) ? "NaN" : Long.toHexString(Double.doubleToRawLongBits(x)); }

    static void sp3(RustContext ctx, int copies) throws Exception {
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sp3");
        List<String> files = List.of("example-a-1.sp3", "example-a-2.sp3", "example-c-1.sp3", "example-c-2.sp3", "example-d-1.sp3", "example-d-3.sp3", "gbm19500_large_gap.sp3", "gbm19500_truncated.sp3", "three-hours.sp3");
        IERSConventions iers = IERSConventions.IERS_2010;
        try (FrameTreeParity.World world = new FrameTreeParity.World(Setup.orekitData(), START.shiftedBy(-86400), START.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(iers, false))) {
            Pair earth = world.earth().stream().filter(k -> k.orekit().getName().contains("ITRF")).findFirst().orElseThrow().in(tree), j2000 = world.earth().stream().filter(k -> k.orekit().getName().equals("EME2000")).findFirst().orElseThrow().in(tree);
            Frame gcrf = FramesFactory.getGCRF(), itrf = earth.orekit(), eme = FramesFactory.getEME2000();
            for (String name : files) for (int k = 0; k < copies; k++) {
                byte[] text = Files.readAllBytes(folder.resolve(name));
                if (k > 0) text = SpoiledSp3.accuracies(new String(text, StandardCharsets.ISO_8859_1), r).getBytes(StandardCharsets.ISO_8859_1);
                byte[] bytes = text;
                int samples = 1 + k % 6;
                Frame from = k % 2 == 0 ? itrf : gcrf;
                SP3 java;
                try { java = new SP3Parser(Constants.EIGEN5C_EARTH_MU, samples, n -> from).parse(new DataSource(name, () -> new ByteArrayInputStream(bytes))); } catch (RuntimeException e) { continue; }
                try (RustSp3 rust = new RustSp3(ctx, text)) {
                    String other = List.of(name, "nsgf.orb.lageos1.160305.v00.sp3", "x/nsgf.orb.a.v00.sp3", "nsgf.orb..v00.sp3", "nsgf.orb.a.v70.sp3", "xnsgf.orb.v00.v00.sp3", "nsgf.orb.a.v00.sp3 ").get(k % 7);
                    same(name + ", header", header(java, other, new String(text, StandardCharsets.UTF_8)), rust.header(other, text));
                    clocks(name, java, rust, samples);
                    same(name + ", written", written(java), written(rust));
                    if (rust.satellites.isEmpty()) continue;
                    int rustFrom = k % 2 == 0 ? earth.rust() : RustFrameTree.GCRF;
                    record To(Frame orekit, int rust, String name, int year) { }
                    for (To to : List.of(new To(gcrf, RustFrameTree.GCRF, "GCRF", 0), new To(eme, j2000.rust(), "EME2K", 1))) {
                        SP3 moved = SP3.changeFrame(java, to.orekit);
                        same("name of the frame", moved.getHeader().getCoordinateSystem(), to.name);
                        try (RustSp3 got = rust.moved(tree, rustFrom, to.rust, to.year)) {
                            same(name + " in " + to.name + ", header", header(moved, "", ""), got.header("", new byte[0]));
                            points(name + " in " + to.name, moved, got);
                            same(name + " in " + to.name + ", written", written(moved), written(got));
                            // joined with itself, which keeps the accuracies
                            String joined = null, both = null;
                            try { joined = written(SP3.splice(List.of(moved))); } catch (RuntimeException e) { /* refused */ }
                            try (RustSp3 one = RustSp3.splice(ctx, List.of(got))) { both = written(one); } catch (IOException e) { /* refused */ }
                            same(name + " in " + to.name + ", joined", joined, both);
                        }
                    }
                }
            }
            for (ITRFVersion v : ITRFVersion.values()) {
                Frame versioned = FramesFactory.getITRF(v, iers, true);
                try (RustSp3 rust = new RustSp3(ctx, Files.readAllBytes(folder.resolve(files.getFirst()))); RustSp3 got = rust.moved(tree, 0, 0, v.getYear())) {
                    same("name of " + v, IGSUtils.frameName(versioned), got.header("", new byte[0]).split("\n")[1].split("\\|")[18]);
                }
            }
        }
        report("SP3 files: headers, clocks, other frames");
    }

    static String written(SP3 file) {
        StringBuilder out = new StringBuilder();
        try { new SP3Writer(out, "", TimeScalesFactory.getTimeScales()).write(file); } catch (IOException | RuntimeException e) { return "refused"; }
        return out.toString();
    }

    static String written(RustSp3 file) { try { return new String(file.write(), StandardCharsets.UTF_8); } catch (IOException e) { return "refused"; } }

    /** All points, asked for one by one. */
    static void points(String name, SP3 java, RustSp3 rust) {
        try (Arena arena = Arena.ofConfined()) {
            for (int s = 0; s < rust.satellites.size(); s++) for (SP3Segment segment : java.getEphemeris(rust.satellites.get(s)).getSegments()) {
                List<SP3Coordinate> all = segment.getCoordinates();
                MemorySegment out = arena.allocate(88L * all.size(), 8);
                rust.states(s, 1, all.size(), RustTles.epochs(arena, all.stream().map(SP3Coordinate::getDate).toList()), out);
                for (int i = 0; i < all.size(); i++) {
                    SP3Coordinate c = all.get(i);
                    // a later segment that starts at the same date has the state there
                    Vector3D p = c.getPosition();
                    same(name + ", position", p.toArray(), out.asSlice(88L * i, 24).toArray(JAVA_DOUBLE));
                    if (java.getHeader().getFilter() == CartesianDerivativesFilter.USE_PV) same(name + ", velocity", c.getVelocity().toArray(), out.asSlice(88L * i + 32, 24).toArray(JAVA_DOUBLE));
                }
            }
        }
    }

    static void clocks(String name, SP3 java, RustSp3 rust, int samples) {
        for (int s = 0; s < rust.satellites.size(); s++) {
            SP3Ephemeris e = java.getEphemeris(rust.satellites.get(s));
            List<AbsoluteDate> dates = new ArrayList<>(List.of(java.getHeader().getEpoch().shiftedBy(-1)));
            for (SP3Segment g : e.getSegments()) { dates.addAll(List.of(g.getStart(), g.getStop(), g.getStop().shiftedBy(1e-9))); for (int i = 0; i < 6; i++) dates.add(g.getStart().shiftedBy(u(0, 1) * g.getStop().durationFrom(g.getStart()))); }
            org.orekit.time.clocks.ClockModel model = null;
            try { model = e.extractClockModel(); } catch (RuntimeException x) { /* none */ }
            double[][] got = rust.clocks(s, samples, dates);
            for (int i = 0; i < dates.size(); i++) {
                double[] want = nothing(3);
                try { var o = model.getOffset(dates.get(i)); want = new double[] {o.getBias(), o.getRate(), o.getAcceleration()}; } catch (RuntimeException x) { /* none there */ }
                same(name + ", clock", want, got[i]);
            }
        }
    }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        Path data = Setup.orekitData();
        START = new AbsoluteDate(2024, 2, 28, TimeScalesFactory.getUTC());
        GroundParity.frames();
        try (RustContext ctx = new RustContext(data)) {
            EphemerisFileParity.ctx = ctx;
            orbits(ctx, passes);
            attitudes(passes);
            sp3(ctx, Math.max(4, Math.min(14, passes / 50)));
        }
        System.out.println(RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** SP3 files with other accuracies, orbit types and kinds of data. */
    static final class SpoiledSp3 {
        static String accuracies(String text, SplittableRandom r) {
            StringBuilder out = new StringBuilder();
            for (String line : text.split("\\R")) {
                if (line.startsWith("#") && line.length() > 55 && !line.startsWith("##")) {
                    String type = List.of("FIT", "EST", "BHN", "EXT", "PRO", "BCT", "HLM", "HLT", "fit", "xyz").get(r.nextInt(10)), used = List.of("ORBIT", "u+U", "  d+D", "mixed", "du+dU", "s+S+u", "SLR").get(r.nextInt(7));
                    line = line.substring(0, 40) + String.format("%5s", used.strip()) + line.substring(45, 52) + type + line.substring(55);
                }
                if ((line.startsWith("P") || line.startsWith("V")) && r.nextInt(4) > 0) {
                    line = String.format("%-60s", line).substring(0, 60);
                    if (r.nextInt(8) == 0) line = line.substring(0, 46) + " 999999.999999";
                    if (r.nextInt(4) > 0) line += String.format(" %2d %2d %2d %3d", r.nextInt(-9, 40), r.nextInt(40), r.nextInt(40), r.nextInt(1, 300)) + (line.startsWith("P") ? List.of(" E   M", "  P  P", " EP  MP").get(r.nextInt(3)) : "");
                }
                out.append(line).append('\n');
            }
            return out.toString();
        }
    }
}
