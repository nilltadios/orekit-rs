package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.orekit.data.*;
import org.orekit.files.general.EphemerisFile;
import org.orekit.files.iirv.*;
import org.orekit.files.iirv.terms.CoordinateSystemTerm;
import org.orekit.files.ilrs.CPFParser;
import org.orekit.files.sp3.*;
import org.orekit.files.stk.*;
import org.orekit.frames.*;
import org.orekit.gnss.IGSUtils;
import org.orekit.propagation.analytical.AggregateBoundedPropagator;
import org.orekit.rust.CcsdsFramesParity.Trees;
import org.orekit.rust.EphemerisFileParity.Input;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.rust.RustEphemerisFile.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static org.orekit.rust.CcsdsFramesParity.*;

/**
 * Compares the frames that CPF, STK, IIRV and SP3 files name, and states and orbits from these files in any frame, with Orekit, bit for bit: the files of Orekit's tests
 * with other frames, dates and units. Argument: how many copies of each file.
 */
public final class EphemerisFramesParity {
    static final int YEAR = EphemerisFileParity.YEAR;
    static final List<String> SYSTEMS = List.of("ICRF", "J2000", "Inertial", "Fixed", "TEMEOfDate", "TrueOfDate", "MeanOfDate");
    static final List<String> NAMES = List.of("GCRF", " GCRF", "gcrf", "EME00", "EME2K", "eme2k", "WGS84", "UNDEF", "ITR20", "ITRF1", "IGS14", "igs08", "IGb14", "IGc20", "SLR08", "IER97", "ITR00", "ITR05", "IGS03", "IGS94", "IGS87", "IGS10", "IGS88", "ITF14");
    static int read;

    static EphemerisFile<?, ?> java(Input f) {
        DataSource source = new DataSource(f.name(), () -> new ByteArrayInputStream(f.text()));
        Frames frames = exact.getFrames();
        return switch (f.format()) {
            case CPF -> new CPFParser(MU, 10, IERSConventions.IERS_2010, TimeScalesFactory.getUTC(), frames).parse(source);
            case IIRV -> new IIRVParser(MU, 10, YEAR, TimeScalesFactory.getUTC()).parse(source);
            default -> {
                Map<STKEphemerisFile.STKCoordinateSystem, Frame> all = new EnumMap<>(STKEphemerisFile.STKCoordinateSystem.class);
                for (var s : STKEphemerisFile.STKCoordinateSystem.values()) all.put(s, switch (s) {
                    case ICRF, INERTIAL -> frames.getGCRF();
                    case J2000 -> frames.getEME2000();
                    case TEME_OF_DATE -> frames.getTEME();
                    case FIXED -> frames.getITRF(IERSConventions.IERS_2010, false);
                    case TRUE_OF_DATE -> frames.getTOD(true);
                    case MEAN_OF_DATE -> frames.getMOD(IERSConventions.IERS_2010);
                });
                yield new STKEphemerisFileParser("", MU, TimeScalesFactory.getUTC(), all).parse(source);
            }
        };
    }

    /** Earth orientations of all conventions, the usual ones last. */
    static Sources sources(boolean tides) { return new Sources(Arrays.stream(IERSConventions.values()).map(c -> world.context(c, tides)).toList(), world.ephemeris); }

    static String text(Input f) { return new String(f.text(), StandardCharsets.UTF_8); }

    /** The same file with its frame number {@code i}, and other units and limits of segments. */
    static Input with(Input f, int i) {
        String text = text(f);
        if (f.format() == Format.CPF) text = Pattern.compile("(?m)^(H2( +\\S+){18} +)\\d").matcher(text).replaceFirst(m -> m.group(1) + i % 4);
        if (f.format() == Format.STK) text = text.replaceAll("(CoordinateSystem\\s+)\\w+", "$1" + SYSTEMS.get(i % 7)).replaceAll("(DistanceUnit\\s+)\\w+", "$1" + (i % 2 == 0 ? "Kilometers" : "Meters"));
        if (f.format() == Format.IIRV) {
            // the digit of the coordinate system, and the checksum of its line, in every vector
            String[] lines = text.split("\\R", -1);
            for (int k = 3; k < lines.length; k += 18) if (lines[k].length() == 28) {
                String line = lines[k].substring(0, 3) + (1 + i % 7) + lines[k].substring(4, 25);
                lines[k] = line + "%03d".formatted(line.chars().filter(Character::isDigit).map(c -> c - '0').sum());
            }
            text = String.join("\n", lines);
        }
        return new Input(f.format(), f.name() + ", frame " + i, text.getBytes(StandardCharsets.UTF_8));
    }

    static void compare(Input f, List<Known> known) {
        EphemerisFile<?, ?> java;
        try { java = java(f); } catch (RuntimeException e) { return; }
        Sources sources = sources(f.format() != Format.IIRV);
        RustContext context = sources.contexts().getLast();
        try (RustEphemerisFile rust = new RustEphemerisFile(context, f.format(), f.text(), f.format() == Format.IIRV ? YEAR : 10); Trees t = Trees.make(known)) {
            read++;
            var segments = segments(java);
            for (int i = 0; i < segments.size(); i++) {
                var s = segments.get(i);
                int number = i;
                if (named(t, s, rust, sources, i, f.name()) == null) return;
                List<AbsoluteDate> dates = within(s.getStart(), s.getStop());
                ephemeris(t, s::getPropagator, true, dates, f.name(), (to, what) -> rust.states(t.tree(), sources, true, number, MU, to, what, dates));
            }
            boolean own = !(java instanceof IIRVEphemerisFile);
            var satellite = java.getSatellites().values().iterator().next();
            List<AbsoluteDate> dates = new ArrayList<>();
            segments.forEach(s -> dates.addAll(within(s.getStart(), s.getStop())));
            ephemeris(t, () -> own ? satellite.getPropagator() : new AggregateBoundedPropagator(segments.stream().map(s -> s.getPropagator()).toList()), false, dates, f.name(), (to, what) -> rust.states(t.tree(), sources, false, 0, MU, to, what, dates));
        } catch (IOException e) { }
    }

    /** The segments; those of an IIRV, which take their frames from Orekit's usual data, get exact ones. */
    static List<? extends EphemerisFile.EphemerisSegment<?>> segments(EphemerisFile<?, ?> file) {
        if (!(file instanceof IIRVEphemerisFile iirv)) return EphemerisFileParity.segments(file);
        return EphemerisFileParity.segments(file).stream().map(s -> new Exact<>(s, iirv.getIIRV().getVectors().getFirst().getCoordinateSystem())).toList();
    }

    record Exact<C extends TimeStampedPVCoordinates>(EphemerisFile.EphemerisSegment<C> of, CoordinateSystemTerm system) implements EphemerisFile.EphemerisSegment<C> {
        @Override public double getMu() { return of.getMu(); }
        @Override public Frame getFrame() { return system.getFrame(exact); }
        @Override public int getInterpolationSamples() { return of.getInterpolationSamples(); }
        @Override public CartesianDerivativesFilter getAvailableDerivatives() { return of.getAvailableDerivatives(); }
        @Override public List<C> getCoordinates() { return of.getCoordinates(); }
        @Override public AbsoluteDate getStart() { return of.getStart(); }
        @Override public AbsoluteDate getStop() { return of.getStop(); }
    }

    /** The frame of a segment on both sides, or null and the same kind of error. */
    static Pair named(Trees t, EphemerisFile.EphemerisSegment<?> s, RustEphemerisFile rust, Sources sources, int i, String where) {
        Object want = made(s::getFrame), got = made(() -> rust.frame(t.tree(), sources, i));
        if (!(want instanceof String w)) return frame(t, s::getFrame, () -> rust.frame(t.tree(), sources, i), date(), where);
        if (got instanceof String) errors(where); else answers.add(w, "", where);
        return null;
    }

    /** SP3 files with every name of a frame. */
    static void sp3(int copies, List<Known> known) throws Exception {
        Sources sources = sources(true);
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/sp3");
        for (String file : List.of("example-a-1.sp3", "example-c-1.sp3", "example-d-3.sp3", "gbm19500_large_gap.sp3", "three-hours.sp3")) for (int k = 0; k < Math.max(NAMES.size(), copies); k++) {
            String name = NAMES.get(k % NAMES.size());
            byte[] text = new String(Files.readAllBytes(folder.resolve(file)), StandardCharsets.UTF_8).replaceFirst("(?s)^(.{46}).{5}", "$1" + "%-5s".formatted(name)).getBytes(StandardCharsets.UTF_8);
            int samples = k < 8 ? k + 1 : r.nextInt(1, 9);
            String where = file + " in " + name;
            Object made = made(() -> new SP3Parser(MU, samples, n -> IGSUtils.guessFrame(exact.getFrames(), n)).parse(new DataSource(file, () -> new ByteArrayInputStream(text))));
            try (RustSp3 rust = new RustSp3(sources.contexts().getLast(), text); Trees t = Trees.make(known)) {
                if (made instanceof String w) {
                    if (made(() -> rust.frame(t.tree(), sources)) instanceof String) errors(where); else answers.add(w, "", where);
                    continue;
                }
                SP3 java = (SP3) made;
                read++;
                for (int n = 0; n < 8; n++) {
                    int number = r.nextInt(rust.satellites.size());
                    SP3Ephemeris satellite = java.getSatellites().get(rust.satellites.get(number));
                    Pair own = frame(t, satellite::getFrame, () -> rust.frame(t.tree(), sources), date(), where);
                    if (satellite.getSegments().isEmpty()) continue;
                    List<AbsoluteDate> dates = new ArrayList<>();
                    satellite.getSegments().forEach(s -> { if (dates.size() < 12) dates.addAll(within(s.getStart(), s.getStop())); });
                    ephemeris(t, satellite::getPropagator, false, dates, where, (to, what) -> rust.states(t.tree(), own.rust(), number, samples, MU, to, what, dates));
                }
            }
        }
    }

    public static void main(String[] args) throws Exception {
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 28;
        Path data = Setup.orekitData();
        TimeScale tdb = TimeScalesFactory.getTDB();
        from = new AbsoluteDate(1995, 1, 1, tdb).shiftedBy(86400);
        to = new AbsoluteDate(2030, 1, 1, tdb).shiftedBy(-86400);
        world = new World(data, from.shiftedBy(-86400), to.shiftedBy(86400));
        exact = exact();
        List<Known> known = new ArrayList<>(world.earth());
        known.addAll(world.bodies());
        List<Input> files = EphemerisFileParity.files();
        for (Input f : files) if (f.format() != Format.OEM) for (int i = 0; i < copies; i++) compare(with(f, i), known);
        sp3(copies, known);
        System.out.println(read + " files read by both");
        answers.report();
        System.out.println(RustErrors.compared());
        RustErrors.OTHER.values().forEach(System.out::println);
        changes.compare("frames of files to other ones");
        STATES.forEach((name, table) -> table.compare("ephemerides in other frames, " + name));
        boolean same = BodyFramesParity.failures == 0 && read > 0;
        System.out.println(same ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(same ? 0 : 1);
    }
}
