package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.data.*;
import org.orekit.files.ccsds.ndm.*;
import org.orekit.files.ccsds.ndm.odm.CartesianCovariance;
import org.orekit.files.ccsds.ndm.odm.oem.*;
import org.orekit.files.ccsds.utils.generation.KvnGenerator;
import org.orekit.files.general.EphemerisFile;
import org.orekit.files.iirv.*;
import org.orekit.files.iirv.terms.*;
import org.orekit.files.ilrs.*;
import org.orekit.files.stk.*;
import org.orekit.frames.*;
import org.orekit.propagation.BoundedPropagator;
import org.orekit.propagation.analytical.AggregateBoundedPropagator;
import org.orekit.rust.RustEphemerisFile.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares OEM, CPF, STK and IIRV ephemeris files with Orekit, bit for bit: what is read, interpolated states, files written again, and which files
 * are refused, on the files of Orekit's own tests and on damaged copies of them; then the speed.
 */
public final class EphemerisFileParity {
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    /** Reasons why only Rust refuses a file: Orekit drops or invents data there, or the feature is not ported. */
    static final List<String> STRICTER = List.of("segment without states", "incomplete covariance", "incomplete state vector", "state vector without EPOCH",
        "message without segments", "cannot read CPF line", "the CPF file has no", "points in the STK file instead of", "cannot read STK line", "is not supported",
        "of vector", "the last vector is incomplete", "the settings of vector", "has a wrong number", "there are no line breaks");
    /** Year of the first vector of an IIRV. */
    static final int YEAR = 2024;

    static final String SPOILERS = " 0123456789.-+eTZ:=_[]<>/&#\"\tAa\u00e9NaN";

    /** Files of one kind, read by both sides. */
    record Input(Format format, String name, byte[] text) { }

    /** Without and, as in Orekit's CPF files, with ocean tides in the Earth orientation. */
    static RustContext ctx, tides;
    static Frame tidalItrf;
    static SplittableRandom random = Seeds.random(7);
    static long compared, differ, written;
    /** Name of the satellite of STK files, which do not have one. */
    static String stk = "";
    static String first = "";

    static EphemerisFile<?, ?> java(Input f) {
        DataSource source = new DataSource(f.name, () -> new ByteArrayInputStream(f.text));
        return switch (f.format) {
            case OEM -> new ParserBuilder().withMu(MU).buildOemParser().parse(source);
            case CPF -> new CPFParser().parse(source);
            case IIRV -> new IIRVParser(MU, 10, YEAR, TimeScalesFactory.getUTC()).parse(source);
            case STK -> {
                Map<STKEphemerisFile.STKCoordinateSystem, Frame> frames = new EnumMap<>(STKEphemerisFile.STKCoordinateSystem.class);
                for (var s : STKEphemerisFile.STKCoordinateSystem.values()) frames.put(s, switch (s) {
                    case ICRF, INERTIAL -> FramesFactory.getGCRF();
                    case J2000 -> FramesFactory.getEME2000();
                    case TEME_OF_DATE -> GroundParity.teme;
                    case FIXED -> GroundParity.itrf;
                    case TRUE_OF_DATE -> FramesFactory.getTOD(true);
                    case MEAN_OF_DATE -> FramesFactory.getMOD(IERSConventions.IERS_2010);
                });
                yield new STKEphemerisFileParser(stk, MU, TimeScalesFactory.getUTC(), frames).parse(source);
            }
        };
    }

    static RustEphemerisFile rust(Input f) throws IOException { return new RustEphemerisFile(f.format == Format.CPF ? tides : ctx, f.format, f.text, switch (f.format) { case CPF -> 10; case IIRV -> YEAR; default -> 1; }); }

    static void same(String what, Object java, Object rust) {
        compared++;
        if (!java.equals(rust) && differ++ == 0) first = what + ": java=" + java + " rust=" + rust;
    }

    /** Equal bits, any NaN being equal to any other. */
    static void same(String what, double java, MemorySegment s, long i) {
        compared++;
        double rust = s.getAtIndex(JAVA_DOUBLE, i);
        if (Double.doubleToLongBits(java) != Double.doubleToLongBits(rust) && differ++ == 0) first = what + ": java=" + java + " rust=" + rust;
    }

    static List<Long> pair(AbsoluteDate d) { return List.of(d.getSeconds(), d.getAttoSeconds()); }
    static List<Long> pair(long[] d) { return List.of(d[0], d[1]); }
    static List<Long> pair(MemorySegment s, long i) { return List.of(s.getAtIndex(JAVA_LONG, i), s.getAtIndex(JAVA_LONG, i + 1)); }

    /** The segments in the order of the file. */
    static List<? extends EphemerisFile.EphemerisSegment<?>> segments(EphemerisFile<?, ?> file) {
        if (file instanceof Oem oem) return oem.getSegments();
        return file.getSatellites().values().stream().flatMap(s -> s.getSegments().stream()).toList();
    }

    static void read(Arena arena, EphemerisFile<?, ?> java, RustEphemerisFile rust) {
        var segments = segments(java);
        same("satellites", java.getSatellites().keySet(), rust.satellites.stream().map(Satellite::id).collect(Collectors.toSet()));
        same("segments", segments.size(), rust.segments.size());
        for (int s = 0; s < Math.min(segments.size(), rust.segments.size()); s++) {
            var want = segments.get(s);
            Segment got = rust.segments.get(s);
            same("start", pair(want.getStart()), pair(got.start()));
            same("stop", pair(want.getStop()), pair(got.stop()));
            same("samples", (long) want.getInterpolationSamples(), got.samples());
            same("derivatives", want.getAvailableDerivatives().getMaxOrder(), got.derivatives());
            same("frame", frameName(java, want), got.frame().matches("GCRF|EME2000|TEME|ITRF") && !(java instanceof Oem && got.frame().equals("ITRF")) ? got.frame() : "other");
            same("points", want.getCoordinates().size(), got.points());
            if (want.getCoordinates().size() != got.points()) continue;
            MemorySegment points = rust.points(arena, s);
            for (int i = 0; i < got.points(); i++) {
                TimeStampedPVCoordinates pv = want.getCoordinates().get(i);
                same("date of a point", pair(pv.getDate()), pair(points, 11L * i));
                state("point", pv, points, 11L * i + 2);
            }
            if (!(want instanceof OemSegment oem)) continue;
            List<CartesianCovariance> covariances = oem.getCovarianceMatrices();
            same("covariances", covariances.size(), got.covariances());
            if (covariances.size() != got.covariances()) continue;
            MemorySegment matrices = rust.covariances(arena, s);
            for (int i = 0; i < covariances.size(); i++) {
                AbsoluteDate epoch = covariances.get(i).getEpoch();
                same("date of a covariance", pair(epoch == null ? new AbsoluteDate(TimeOffset.NaN) : epoch), pair(matrices, 38L * i));
                for (int k = 0; k < 36; k++) same("covariance", covariances.get(i).getCovarianceMatrix().getEntry(k / 6, k % 6), matrices, 38L * i + 2 + k);
            }
        }
        if (java instanceof CPF cpf) same("header", header(cpf.getHeader()), rust.header());
        if (java instanceof IIRVEphemerisFile iirv) same("settings", settings(iirv.getIIRV()), rust.header());
        if (java instanceof STKEphemerisFile stk) same("version", stk.getSTKVersion(), rust.header());
    }

    /** Name of the frame of a segment if the Rust code can convert it. */
    static String frameName(EphemerisFile<?, ?> file, EphemerisFile.EphemerisSegment<?> segment) {
        Frame frame;
        try { frame = segment.getFrame(); } catch (RuntimeException e) { return "other"; }
        if (frame == FramesFactory.getGCRF()) return "GCRF";
        if (frame == FramesFactory.getEME2000()) return "EME2000";
        if (frame == FramesFactory.getTEME() || frame == GroundParity.teme) return "TEME";
        if (frame == (file instanceof CPF ? FramesFactory.getITRF(IERSConventions.IERS_2010, false) : GroundParity.itrf)) return "ITRF";
        return "other";
    }

    static void write(Oem java, RustEphemerisFile rust) {
        String want, got;
        try {
            StringBuilder text = new StringBuilder();
            if (java.getHeader().getCreationDate() == null) throw new IllegalArgumentException();
            new WriterBuilder().buildOemWriter().writeMessage(new KvnGenerator(text, OemWriter.KVN_PADDING_WIDTH, "", 0, 0), java);
            want = text.toString();
        } catch (IOException | RuntimeException e) { want = "cannot be written"; }
        try { got = new String(rust.write(RustCcsds.Style.TEXT), StandardCharsets.UTF_8); } catch (IOException e) { got = "cannot be written"; }
        sameText(want, got);
    }

    static void sameText(String want, String got) {
        List<String> a = want.lines().toList(), b = got.lines().toList();
        for (int i = 0; i < Math.max(a.size(), b.size()); i++) same("line " + (i + 1) + " written", i < a.size() ? a.get(i) : "", i < b.size() ? b.get(i) : "");
        same("bytes written", want.length(), got.length());
        if (!want.equals("cannot be written")) written++;
    }

    /** Whether a state can have a 0 with the sign that Orekit cannot write, F136. */
    static boolean hasZero(IIRVVector v) {
        return Stream.of(v.getXPosition(), v.getYPosition(), v.getZPosition()).anyMatch(x -> x.value() == 0)
            || Stream.of(v.getXVelocity(), v.getYVelocity(), v.getZVelocity(), v.getSolarReflectivityCoefficient()).anyMatch(x -> x.value().equals(-0.0));
    }

    /** A CPF or an IIRV written in both ways. */
    static void write(EphemerisFile<?, ?> java, RustEphemerisFile rust) {
        for (boolean all : new boolean[] {false, true}) {
            StringBuilder text = new StringBuilder();
            String got;
            try {
                if (java instanceof CPF cpf) new CPFWriter(cpf.getHeader(), TimeScalesFactory.getUTC(), all).write(text, cpf);
                else new StreamingIIRVFileWriter(text, all ? IIRVMessage.IncludeMessageMetadata.ALL_VECTORS : IIRVMessage.IncludeMessageMetadata.FIRST_VECTOR_ONLY).writeIIRVMessage(((IIRVEphemerisFile) java).getIIRV());
            } catch (IOException | RuntimeException e) {
                if (java instanceof IIRVEphemerisFile iirv && iirv.getIIRV().getVectors().stream().anyMatch(EphemerisFileParity::hasZero)) continue;
                text.replace(0, text.length(), "cannot be written"); if (differ == 0) System.out.println("  Orekit: " + e);
            }
            try { got = new String(rust.write(all), StandardCharsets.UTF_8); } catch (IOException e) { got = "cannot be written"; }
            sameText(text.toString(), got);
        }
    }

    static String settings(IIRVMessage m) {
        StringBuilder out = new StringBuilder();
        for (IIRVVector v : m.getVectors()) {
            if (out.isEmpty()) out.append(Stream.of(v.getMessageType().toEncodedString(), v.getMessageID().value(), v.getMessageSource().toEncodedString(), v.getMessageClass().value(), v.getOriginIdentification().toEncodedString(),
                v.getRoutingIndicator().toEncodedString(), v.getVectorType().value(), v.getDataSource().value(), v.getCoordinateSystem().value(), v.getSupportIdCode().value(), v.getVehicleIdCode().value(),
                v.getOriginatorRoutingIndicator().toEncodedString()).map(String::valueOf).collect(Collectors.joining("|")));
            out.append('\n').append(v.getSequenceNumber().value()).append('|').append(v.getDayOfYear().value()).append('|').append(v.getVectorEpoch().toEncodedString());
            for (double x : new double[] {v.getMass().value(), v.getCrossSectionalArea().value(), v.getDragCoefficient().value(), v.getSolarReflectivityCoefficient().value()})
                out.append('|').append(x == Math.rint(x) ? (1 / x < 0 ? "-" : "") + (long) Math.abs(x) : new java.math.BigDecimal(String.valueOf(x)).stripTrailingZeros().toPlainString());
        }
        return out.toString();
    }

    static String header(CPFHeader h) {
        DateComponents day = h.getProductionEpoch();
        return Stream.of(h.getVersion(), h.getSource(), day.getYear() + "-" + day.getMonth() + "-" + day.getDay(), h.getProductionHour(), h.getSequenceNumber(),
            h.getSubDailySequenceNumber(), h.getName(), h.getIlrsSatelliteId(), h.getSic(), h.getNoradId(), h.getStep(), h.isCompatibleWithTIVs(), h.getTargetClass(),
            h.getRefFrameId(), h.getRotationalAngleType(), h.isCenterOfMassCorrectionApplied(), h.getTargetLocation(), h.getPrf(), h.getTranspTransmitDelay(),
            h.getTranspUtcOffset(), h.getTranspOscDrift(), h.getTranspClkRef(), h.getCenterOfMassOffset()).map(String::valueOf).collect(Collectors.joining(" "));
    }

    static void state(String what, PVCoordinates pv, MemorySegment out, long at) {
        Vector3D[] v = pv == null ? null : new Vector3D[] {pv.getPosition(), pv.getVelocity(), pv.getAcceleration()};
        for (int k = 0; k < 9; k++) same(what, v == null ? Double.NaN : v[k / 3].toArray()[k % 3], out, at + k);
    }

    /** A segment moved as it is to another frame, or left where it is. */
    record Moved<C extends TimeStampedPVCoordinates>(EphemerisFile.EphemerisSegment<C> of, Frame frame) implements EphemerisFile.EphemerisSegment<C> {
        @Override public double getMu() { return MU; }
        @Override public Frame getFrame() { return frame; }
        @Override public int getInterpolationSamples() { return of.getInterpolationSamples(); }
        @Override public CartesianDerivativesFilter getAvailableDerivatives() { return of.getAvailableDerivatives(); }
        @Override public List<C> getCoordinates() { return of.getCoordinates(); }
        @Override public AbsoluteDate getStart() { return of.getStart(); }
        @Override public AbsoluteDate getStop() { return of.getStop(); }
    }

    static BoundedPropagator propagator(List<? extends EphemerisFile.EphemerisSegment<?>> segments, Frame frame) {
        List<BoundedPropagator> parts = new ArrayList<>();
        for (var s : segments) parts.add(new Moved<>(s, frame).getPropagator());
        return new AggregateBoundedPropagator(parts);
    }

    /** Dates at, between and around the points of some segments. */
    static List<AbsoluteDate> dates(List<? extends EphemerisFile.EphemerisSegment<?>> segments, int n) {
        List<AbsoluteDate> edges = new ArrayList<>(), dates = new ArrayList<>();
        for (var s : segments) {
            var points = s.getCoordinates();
            edges.addAll(List.of(s.getStart(), s.getStop(), points.getFirst().getDate(), points.getLast().getDate(), points.get(random.nextInt(points.size())).getDate()));
        }
        for (AbsoluteDate d : edges.subList(0, Math.min(edges.size(), n))) dates.addAll(List.of(d, d.shiftedBy(1e-18), d.shiftedBy(-1e-18)));
        AbsoluteDate from = Collections.min(edges), to = Collections.max(edges);
        for (int i = 0; i < n; i++) {
            var points = segments.get(random.nextInt(segments.size())).getCoordinates();
            int k = random.nextInt(points.size());
            AbsoluteDate a = points.get(k).getDate(), b = points.get(Math.min(k + 1, points.size() - 1)).getDate();
            dates.add(i % 4 == 0 ? from.shiftedBy(to.durationFrom(from) * (1.1 * random.nextDouble() - 0.05)) : a.shiftedBy(b.durationFrom(a) * random.nextDouble()));
        }
        return dates;
    }

    /** The Rust side of an interpolation. */
    interface Interpolation { void run(long n, MemorySegment epochs, MemorySegment out); }

    static void interpolate(Arena arena, String what, List<AbsoluteDate> dates, Supplier<BoundedPropagator> java, Frame target, boolean accelerations, Interpolation rust) {
        MemorySegment out = arena.allocate(72L * dates.size(), 8);
        BoundedPropagator p = null;
        try { p = java.get(); } catch (RuntimeException e) { }
        boolean usable = true;
        try { rust.run(dates.size(), RustTles.epochs(arena, dates), out); } catch (IllegalArgumentException e) { usable = false; }
        same(what + " can be interpolated", p != null, usable);
        if (p == null || !usable) return;
        for (int i = 0; i < dates.size(); i++) {
            PVCoordinates pv = null;
            try { pv = p.getPVCoordinates(dates.get(i), target); } catch (RuntimeException e) { }
            if (pv != null && !accelerations) pv = new PVCoordinates(pv.getPosition(), pv.getVelocity(), Vector3D.NaN);
            state(what + " at " + dates.get(i), pv, out, 9L * i);
        }
    }

    static Frame itrf(Format format) { return format == Format.CPF ? tidalItrf : GroundParity.itrf; }

    static Frame frame(Format format, String name) {
        return switch (name) {
            case "GCRF" -> FramesFactory.getGCRF();
            case "EME2000" -> FramesFactory.getEME2000();
            case "TEME" -> GroundParity.teme;
            case "ITRF" -> format == Format.OEM ? null : itrf(format);
            default -> null;
        };
    }

    static void states(Arena arena, Input f, EphemerisFile<?, ?> java, RustEphemerisFile rust, int n) {
        // the frame of the file is replaced by an inertial one, so that no transform hides a difference
        Frame gcrf = FramesFactory.getGCRF();
        var segments = segments(java);
        for (int s = 0; s < segments.size(); s++) {
            int number = s;
            interpolate(arena, "segment " + s, dates(segments.subList(s, s + 1), n), () -> new Moved<>(segments.get(number), gcrf).getPropagator(), gcrf, true,
                (m, e, o) -> rust.segmentStates(number, Target.FILE, m, e, o));
        }
        for (int s = 0; s < rust.satellites.size(); s++) {
            int number = s;
            List<? extends EphemerisFile.EphemerisSegment<?>> own = Arrays.stream(rust.satellites.get(s).segments()).mapToObj(segments::get).toList();
            List<AbsoluteDate> dates = dates(own, n);
            interpolate(arena, "satellite " + s, dates, () -> propagator(own, gcrf), gcrf, true, (m, e, o) -> rust.states(number, Target.FILE, m, e, o));
            Set<String> names = Arrays.stream(rust.satellites.get(s).segments()).mapToObj(i -> rust.segments.get(i).frame()).collect(Collectors.toSet());
            Frame from = names.size() == 1 ? frame(f.format, names.iterator().next()) : null;
            if (from == null) continue;
            interpolate(arena, "satellite " + s + " in GCRF", dates, () -> propagator(own, from), gcrf, false, (m, e, o) -> rust.states(number, Target.GCRF, m, e, o));
            interpolate(arena, "satellite " + s + " in ITRF", dates, () -> propagator(own, from), itrf(f.format), false, (m, e, o) -> rust.states(number, Target.ITRF, m, e, o));
        }
    }

    /** Compares one file; returns what happened to it. */
    static String compare(Input f, int n) {
        EphemerisFile<?, ?> java = null;
        String refused = null;
        try { java = java(f); } catch (RuntimeException e) { refused = String.valueOf(e.getMessage()).lines().findFirst().orElse("") + (e instanceof org.orekit.errors.OrekitException ? "" : " (" + e.getClass().getSimpleName() + ")"); }
        try (RustEphemerisFile rust = rust(f); Arena arena = Arena.ofConfined()) {
            if (java == null && f.format == Format.CPF && refused.contains("ArrayIndexOutOfBounds")) return "only Orekit refuses it: empty comment";
            if (java == null) {
                if (differ++ == 0) first = "only Orekit refuses it: " + refused;
                return "only Orekit refuses it: " + refused;
            }
            read(arena, java, rust);
            if (java instanceof Oem oem) write(oem, rust); else if (!(java instanceof STKEphemerisFile)) write(java, rust);
            states(arena, f, java, rust, n);
            return "read by both";
        } catch (IOException e) {
            if (java == null) return "refused by both: " + e.getMessage();
            if ((STRICTER.stream().noneMatch(e.getMessage()::contains) || !unused(f, java, e.getMessage())) && differ++ == 0) first = "only Rust refuses it: " + e.getMessage();
            return "only Rust refuses it: " + e.getMessage();
        }
    }

    /** Whether a CPF line refused by Rust is one that Orekit skips: without it, Orekit reads the same. */
    static boolean unused(Input f, EphemerisFile<?, ?> java, String message) {
        if (!message.startsWith("cannot read CPF line ")) return true;
        List<String> lines = new ArrayList<>(new String(f.text, StandardCharsets.UTF_8).lines().toList());
        lines.remove(Integer.parseInt(message.replaceAll("(?s)\\D*(\\d+).*", "$1")) - 1);
        try {
            CPF without = (CPF) java(new Input(f.format, f.name, (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8)));
            return summary(without).equals(summary((CPF) java));
        } catch (RuntimeException e) { return false; }
    }

    /** A file without the line whose number is the first one in a message. */
    static byte[] withoutLine(byte[] file, String message) { return withLine(file, message, ""); }

    /** The same with another text for the line, which has its own end. */
    static byte[] withLine(byte[] file, String message, String other) {
        List<String> lines = new ArrayList<>(List.of(new String(file, StandardCharsets.UTF_8).split("(?<=\n)|(?<=\r)(?!\n)")));
        lines.set(Integer.parseInt(message.replaceAll("(?s)\\D*(\\d+).*", "$1")) - 1, other);
        return String.join("", lines).getBytes(StandardCharsets.UTF_8);
    }

    static String summary(CPF f) {
        return header(f.getHeader()) + segments(f).stream().flatMap(s -> s.getCoordinates().stream()).map(p -> p.getDate() + " " + p).toList();
    }

    static List<Input> files() throws IOException {
        Path resources = Path.of(System.getProperty("orekit.repo"), "src/test/resources");
        List<Input> files = new ArrayList<>();
        for (var from : Map.of("ccsds/odm/oem", Format.OEM, "ilrs", Format.CPF, "stk", Format.STK, "iirv", Format.IIRV, "iirv/invalid", Format.IIRV, "orbit-determination/Lageos2", Format.CPF).entrySet()) {
            try (var list = Files.list(resources.resolve(from.getKey()))) {
                for (Path p : list.filter(Files::isRegularFile).toList()) {
                    String name = p.getFileName().toString();
                    if (from.getValue() == Format.CPF ? name.contains("cpf") : true) files.add(new Input(from.getValue(), name, Files.readAllBytes(p)));
                }
            }
        }
        files.sort(Comparator.comparing(Input::format).thenComparing(Input::name));
        return files;
    }

    /** The same file with another time system and with a frame that both sides can convert. */
    static Input converted(Input f, int i) {
        String text = new String(f.text, StandardCharsets.UTF_8), frame = List.of("GCRF", "EME2000", "TEME", "ICRF", "J2000").get(i % 5);
        String time = List.of("GPS", "TAI", "TCB", "TDB", "TCG", "TT", "UTC").get(i % 7);
        for (var change : Map.of("CENTER_NAME", "EARTH", "REF_FRAME", frame, "TIME_SYSTEM", time).entrySet())
            text = text.replaceAll("(?m)^(\\s*" + change.getKey() + "\\s*=).*$", "$1 " + change.getValue())
                .replaceAll("(<" + change.getKey() + ">)[^<]*", "$1" + change.getValue());
        text = text.replaceAll("(CoordinateSystem\\s+)\\w+", "$1" + List.of("ICRF", "J2000", "Inertial", "Fixed", "TEMEOfDate").get(i % 5));
        // the last state of a CPF just before midnight, which is written as the next day, and the others with more decimals than are written
        // a year with five digits
        if (f.format == Format.CPF && i == 0) text = text.replaceFirst("(?m)^([Hh]2(?: +\\S+){9} +)(\\d{4}) ", "$1$28 ");
        if (f.format == Format.CPF) text = text.replaceFirst("(?s)(.*\n10 +\\S+ +\\d+ +)[\\d.]+", "$1" + "86399.999999" + (i + 2)).replaceAll("(?m)^(10 +\\S+ +\\d+ +\\d+)\\.0+ ", "$1.123456" + (i + 2) + " ");
        return new Input(f.format, f.name + " with " + frame + " and " + time, text.getBytes(StandardCharsets.UTF_8));
    }

    /** A copy with one to three random changes of lines, words or characters. */
    static Input damaged(Input f) { return new Input(f.format, f.name, damaged(f.text, random, 60)); }

    static byte[] damaged(byte[] text, SplittableRandom random, int longest) {
        List<String> lines = new ArrayList<>(new String(text, StandardCharsets.UTF_8).lines().toList());
        // long tables are shortened so that the changes also hit the headers
        while (lines.size() > longest) lines.subList(20 + random.nextInt(lines.size() - 40), lines.size() - 15).clear();
        for (int k = 0; k <= random.nextInt(3) && !lines.isEmpty(); k++) {
            int i = random.nextInt(lines.size()), j = random.nextInt(lines.size());
            String line = lines.get(i);
            int at = random.nextInt(line.length() + 1), to = Math.min(line.length(), at + 1 + random.nextInt(4));
            String other = lines.get(j);
            switch (random.nextInt(8)) {
                case 0 -> lines.remove(i);
                case 1 -> lines.add(j, line);
                case 2 -> Collections.swap(lines, i, j);
                case 3 -> lines.set(i, line.substring(0, at) + line.substring(to));
                case 4 -> lines.set(i, line.substring(0, at) + SPOILERS.charAt(random.nextInt(SPOILERS.length())) + line.substring(at));
                case 5 -> lines.set(i, line.substring(0, at) + other.substring(Math.min(other.length(), at)));
                case 6 -> lines.subList(i, lines.size()).clear();
                default -> lines.set(i, line.replace(line.contains("=") ? "=" : " ", random.nextBoolean() ? "" : "  "));
            }
        }
        return (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int copies = args.length > 0 ? Integer.parseInt(args[0]) : 60;
        GroundParity.frames();
        ctx = new RustContext(data);
        tides = new RustContext(data, true);
        tidalItrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(true), "exact ITRF with tides");
        List<Input> files = files();
        int failed = 0, read = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        for (Input f : files) {
            compared = differ = 0;
            String outcome = compare(f, 40);
            if (outcome.equals("read by both")) read++;
            if (outcome.startsWith("only Rust") && differ++ == 0) first = outcome;
            for (int i = 0; i < 7; i++) {
                String other = compare(converted(f, i), 10);
                if (outcome.equals("read by both") && other.startsWith("only Rust") && differ++ == 0) first = other;
                outcomes.merge(f.format + " " + other.replaceAll("(?s): .*", ""), 1, Integer::sum);
            }
            if (differ > 0) failed++;
            System.out.printf("%s %s: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", f.name, outcome, compared, differ, differ == 0 ? "" : "; first: " + first);
        }
        System.out.println("     with other frames, time systems and times: " + outcomes);
        outcomes.clear();
        compared = differ = 0;
        for (Input f : files) for (int i = 0; i < copies; i++) {
            Input d = damaged(f);
            long before = differ;
            String outcome = compare(d, 5);
            outcomes.merge(outcome.replaceAll("(?s): .*", "") + (outcome.startsWith("only") ? STRICTER.stream().filter(outcome::contains).findFirst().map(r -> " (" + r + ")").orElse("") : ""), 1, Integer::sum);
            if (differ > before && before < 20 * (args.length - 1)) System.out.println("--- " + f.name + ": " + outcome + (outcome.startsWith("only") ? "" : ", first: " + first) + "\n" + new String(d.text, StandardCharsets.UTF_8));
        }
        if (differ > 0) failed++;
        System.out.printf("%s damaged copies: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        if (!vectors(files, copies)) failed++;
        System.out.printf("%,d messages written by both%n", written);
        for (Input f : List.of(large(Format.OEM), large(Format.CPF), large(Format.STK))) if (!speed(f)) failed++;
        System.out.println(failed == 0 && read > 0 ? "ALL BIT-IDENTICAL in " + read + " files" : failed + " TESTS FAILED");
        System.exit(failed == 0 && read > 0 ? 0 : 1);
    }

    /** IIRV files with other digits and right checksums, and messages made of states. */
    static boolean vectors(List<Input> files, int copies) throws IOException {
        compared = differ = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        Input like = null;
        for (Input f : files) {
            if (f.format != Format.IIRV || f.name.matches("blank.*|missing.*")) continue;
            for (int i = 0; i < 5 * copies; i++) {
                String[] lines = new String(f.text, StandardCharsets.UTF_8).split("\\R", -1);
                int rate = 1 << random.nextInt(3, 14);
                for (int k = 0; k < lines.length; k++) {
                    char[] c = lines[k].toCharArray();
                    int line = k / 3 % 6;
                    boolean sum = line > 0 && line < 5 && c.length > 3;
                    int end = sum ? c.length - 3 : c.length;
                    for (int j = 0; j < end; j++) if (random.nextInt(rate) == 0) {
                        if (Character.isDigit(c[j])) c[j] = (char) ('0' + random.nextInt(random.nextInt(4) == 0 ? 10 : 2)); else if (line > 1 && line < 5) c[j] = c[j] == ' ' ? '-' : ' ';
                    }
                    int total = 0;
                    for (int j = 0; j < end; j++) total += Character.isDigit(c[j]) ? c[j] - '0' : c[j] == '-' ? 1 : 0;
                    lines[k] = new String(c, 0, end) + (sum ? String.format("%03d", total) : "");
                }
                Input changed = new Input(f.format, f.name, String.join("\n", lines).getBytes(StandardCharsets.UTF_8));
                String outcome = compare(changed, 5);
                outcomes.merge(outcome.replaceAll(": .*", ""), 1, Integer::sum);
                if (like == null || outcome.equals("read by both") && random.nextInt(5) == 0) like = changed;
                states(like);
            }
        }
        System.out.printf("%s changed IIRV files: %s; %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0;
    }

    /** A message of random states with the settings of another one. */
    static void states(Input like) throws IOException {
        IIRVVector old = ((IIRVEphemerisFile) java(like)).getIIRV().getVectors().getFirst();
        IIRVBuilder builder = new IIRVBuilder(TimeScalesFactory.getUTC());
        builder.setMessageType(old.getMessageType()); builder.setMessageID(old.getMessageID()); builder.setMessageSource(old.getMessageSource()); builder.setMessageClass(old.getMessageClass());
        builder.setOriginIdentification(old.getOriginIdentification()); builder.setRoutingIndicator(old.getRoutingIndicator()); builder.setVectorType(old.getVectorType()); builder.setDataSource(old.getDataSource());
        builder.setCoordinateSystem(old.getCoordinateSystem()); builder.setSupportIdCode(old.getSupportIdCode()); builder.setVehicleIdCode(old.getVehicleIdCode());
        builder.setOriginatorRoutingIndicator(old.getOriginatorRoutingIndicator()); builder.setMass(old.getMass()); builder.setCrossSectionalArea(old.getCrossSectionalArea());
        builder.setDragCoefficient(old.getDragCoefficient()); builder.setSolarReflectivityCoefficient(old.getSolarReflectivityCoefficient());
        // around a new year, a leap second and midnight
        AbsoluteDate start = new AbsoluteDate(random.nextInt(4) == 0 ? 2016 : random.nextInt(1975, 2030), 12, 31, 23, 58, 0.0, TimeScalesFactory.getUTC());
        List<TimeStampedPVCoordinates> points = new ArrayList<>();
        double size = Math.pow(10, 13 * random.nextDouble()), speed = Math.pow(10, 6.2 * random.nextDouble() - 1);
        for (int i = 0; i < 12; i++) {
            double[] v = random.doubles(6, -1, 1).toArray();
            points.add(new TimeStampedPVCoordinates(start.shiftedBy(random.nextInt(3) == 0 ? 20 * i - 1.0e-3 * random.nextDouble() : 20 * i + random.nextDouble()), new Vector3D(size * v[0], size * v[1], size * v[2]),
                new Vector3D(speed * v[3], speed * v[4], speed * v[5])));
        }
        IIRVEphemerisFile want = null;
        try { want = builder.buildEphemerisFile(points); } catch (RuntimeException e) { }
        try (Arena arena = Arena.ofConfined(); RustEphemerisFile settings = rust(like)) {
            MemorySegment states = arena.allocate(88L * points.size(), 8);
            for (int i = 0; i < points.size(); i++) {
                TimeStampedPVCoordinates p = points.get(i);
                states.setAtIndex(JAVA_LONG, 11L * i, p.getDate().getSeconds());
                states.setAtIndex(JAVA_LONG, 11L * i + 1, p.getDate().getAttoSeconds());
                for (int k = 0; k < 6; k++) states.setAtIndex(JAVA_DOUBLE, 11L * i + 2 + k, (k < 3 ? p.getPosition() : p.getVelocity()).toArray()[k % 3]);
            }
            try (RustEphemerisFile got = settings.withStates(points.size(), states)) {
                same("a message of states", want != null, true);
                if (want == null) return;
                write(want, got);
                read(arena, want, got);
            } catch (IOException e) { same("a message of states", want == null ? "refused" : "made", "refused"); }
        }
    }

    /** A made-up file with numbers of all lengths. */
    static Input large(Format format) {
        int n = 20_000;
        SplittableRandom r = Seeds.random(3);
        StringBuilder b = new StringBuilder(switch (format) {
            case OEM -> """
                CCSDS_OEM_VERS = 2.0
                CREATION_DATE = 2024-01-01T00:00:00
                ORIGINATOR = TEST
                META_START
                OBJECT_NAME = SAT
                OBJECT_ID = 2020-001A
                CENTER_NAME = EARTH
                REF_FRAME = EME2000
                TIME_SYSTEM = UTC
                START_TIME = 2016-12-25T00:00:00
                STOP_TIME = 2017-01-07T21:19:00
                INTERPOLATION = HERMITE
                INTERPOLATION_DEGREE = 7
                META_STOP
                """;
            case CPF -> """
                H1 CPF  1  TST 2016 12 25 10  6641 sat
                H2  1234567 7646    43564 2016 12 25  0  0  0 2017  1  7 21 19  0    60 1 1  0 0 0
                H9
                """;
            case IIRV -> throw new IllegalArgumentException();
            case STK -> "stk.v.12.0\nBEGIN Ephemeris\nNumberOfEphemerisPoints " + n + "\nScenarioEpoch 25 Dec 2016 00:00:00.000\nInterpolationSamplesM1 7\n"
                + "CoordinateSystem J2000\nEphemerisTimePosVel\n";
        });
        AbsoluteDate start = new AbsoluteDate(2016, 12, 25, TimeScalesFactory.getUTC());
        for (int i = 0; i < n; i++) {
            double a = 1.1e-3 * 60 * i, tiny = Math.pow(10, -20 * r.nextDouble());
            double[] v = {7000 * Math.cos(a), 7000 * Math.sin(a) + tiny, 100 * r.nextDouble() * tiny, -7.7 * Math.sin(a), 7.7 * Math.cos(a), (r.nextDouble() - 0.5) * tiny};
            String numbers = Arrays.stream(v).mapToObj(x -> " " + x * (format == Format.OEM ? 1 : 1000)).collect(Collectors.joining());
            switch (format) {
                case OEM -> b.append(start.shiftedBy(60.0 * i).getComponents(TimeScalesFactory.getUTC()).toStringWithoutUtcOffset()).append(numbers).append('\n');
                case CPF -> b.append(String.format(Locale.US, "10 0 %d %.6f 0 %.3f %.3f %.3f%n", 57747 + i / 1440, 60.0 * (i % 1440), 1000 * v[0], 1000 * v[1], 1000 * v[2]));
                case IIRV -> { }
                case STK -> b.append(60.0 * i).append(numbers).append('\n');
            }
        }
        if (format != Format.OEM) b.append(format == Format.CPF ? "99\n" : "END Ephemeris\n");
        return new Input(format, "made-up " + format, b.toString().getBytes(StandardCharsets.UTF_8));
    }

    /** Shortest of several runs, in seconds. */
    static double seconds(Runnable work) {
        double best = Double.POSITIVE_INFINITY;
        long end = System.nanoTime() + 1_500_000_000L;
        for (int i = 0; i < 5 || System.nanoTime() < end && i < 200; i++) {
            long t = System.nanoTime();
            work.run();
            best = Math.min(best, 1e-9 * (System.nanoTime() - t));
        }
        return best;
    }

    /** Compares a large file, then times reading it and interpolating in it, on one thread. */
    static boolean speed(Input f) throws IOException {
        compared = differ = 0;
        String outcome = compare(f, 2000);
        EphemerisFile<?, ?> file = java(f);
        List<AbsoluteDate> dates = Stream.generate(() -> file.getSatellites().values().iterator().next().getStart().shiftedBy(1.19e6 * random.nextDouble())).limit(20_000).toList();
        BoundedPropagator p = propagator(segments(file), FramesFactory.getGCRF());
        try (RustEphemerisFile rust = rust(f); Arena arena = Arena.ofConfined()) {
            MemorySegment epochs = RustTles.epochs(arena, dates), out = arena.allocate(72L * dates.size(), 8);
            double[] read = {seconds(() -> java(f)), seconds(() -> { try (var r = rust(f)) { } catch (IOException e) { throw new UncheckedIOException(e); } })};
            double[] states = {seconds(() -> dates.forEach(d -> p.getPVCoordinates(d, FramesFactory.getGCRF()))), seconds(() -> rust.states(0, Target.FILE, dates.size(), epochs, out))};
            System.out.printf("%s %s: %s; %,d values, %,d differ%s; read %.1f MB in %.1f ms, Rust %.2f ms (%.0fx); one state %.2f us, Rust %.3f us (%.0fx)%n",
                differ == 0 && outcome.equals("read by both") ? "PASS" : "FAIL", f.name, outcome, compared, differ, differ == 0 ? "" : "; first: " + first, 1e-6 * f.text.length,
                1e3 * read[0], 1e3 * read[1], read[0] / read[1], 1e6 * states[0] / dates.size(), 1e6 * states[1] / dates.size(), states[0] / states[1]);
        }
        if (file instanceof Oem oem) {
            WriterBuilder builder = new WriterBuilder();
            try (RustEphemerisFile rust = rust(f)) {
                double java = seconds(() -> { try { builder.buildOemWriter().writeMessage(new KvnGenerator(new StringBuilder(), 20, "", 0, 0), oem); } catch (IOException e) { throw new UncheckedIOException(e); } });
                double own = seconds(() -> { try { rust.write(RustCcsds.Style.TEXT); } catch (IOException e) { throw new UncheckedIOException(e); } });
                System.out.printf("     written in %.1f ms, Rust %.2f ms (%.0fx)%n", 1e3 * java, 1e3 * own, java / own);
            }
        }
        return differ == 0 && outcome.equals("read by both");
    }
}
