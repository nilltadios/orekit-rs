package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.regex.Pattern;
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
    static final List<String> STRICTER = List.of("no covariance is open", "metadata at the end of the message", "is not supported");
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

    /** Read like Orekit; reading strictly must refuse the same file if and only if something was noted. */
    static RustEphemerisFile rust(Input f) throws IOException {
        RustContext in = f.format == Format.CPF ? tides : ctx;
        int setting = switch (f.format) { case CPF -> 10; case IIRV -> YEAR; default -> 1; };
        if (f.format != Format.OEM) return new RustEphemerisFile(in, f.format, f.text, setting);
        try (RustReading how = RustReading.likeOrekit()) {
            RustEphemerisFile read = new RustEphemerisFile(in, f.format, f.text, setting, null, how);
            String strict = null;
            try { new RustEphemerisFile(in, f.format, f.text, setting).close(); } catch (IOException e) { strict = e.getMessage(); }
            if ((strict == null) != how.problems().isEmpty() && differ++ == 0) first = "strictly: " + strict + ", but the problems are " + how.problems();
            if (strict != null) noted++;
            return read;
        }
    }

    /** Messages that are read like Orekit only. */
    static long noted;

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

    /** In the order of the Rust side: Orekit's satellites of a CPF have none. */
    static List<? extends EphemerisFile.EphemerisSegment<?>> segments(EphemerisFile<?, ?> file, RustEphemerisFile rust) {
        if (file instanceof Oem oem) return oem.getSegments();
        return rust.satellites.stream().map(s -> (EphemerisFile.SatelliteEphemeris<?, ?>) file.getSatellites().get(s.id())).filter(Objects::nonNull).flatMap(s -> s.getSegments().stream()).toList();
    }

    static void read(Arena arena, EphemerisFile<?, ?> java, RustEphemerisFile rust) {
        var segments = segments(java, rust);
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
                same("date of a point", pair(pv.getDate() == null ? new AbsoluteDate(TimeOffset.NaN) : pv.getDate()), pair(points, 11L * i));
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
        if (java instanceof CPF cpf) {
            same("header", header(cpf.getHeader()), rust.header());
            same("leap second flags and comments", segments.stream().flatMap(s -> s.getCoordinates().stream()).map(p -> "" + ((CPF.CPFCoordinate) p).getLeap()).collect(Collectors.joining(" ")) + "\n" + String.join("\n", cpf.getComments()), rust.remarks());
        }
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
        // large files as text only
        boolean large = java.getSegments().stream().mapToInt(s -> s.getCoordinates().size()).sum() > 2000;
        for (RustCcsds.Style style : large ? List.of(RustCcsds.Style.TEXT) : List.of(RustCcsds.Style.values())) {
            String want, got;
            Exception failure = null;
            try {
                if (java.getHeader().getCreationDate() == null) throw new IllegalArgumentException();
                want = CcsdsParity.write(java, style, 0);
            } catch (IOException | RuntimeException e) { want = "cannot be written"; failure = e; }
            try { got = new String(rust.write(style), StandardCharsets.UTF_8); } catch (IOException e) {
                // Orekit writes XML that is not well-formed
                if (e.getMessage().contains("escaped")) continue;
                got = "cannot be written";
                // Orekit would write the present time
                if (failure != null && java.getHeader().getCreationDate() != null) error(failure, ctx, "", false);
            }
            sameText(want, got);
        }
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
            Exception failure = null;
            try {
                if (java instanceof CPF cpf) new CPFWriter(cpf.getHeader(), TimeScalesFactory.getUTC(), all).write(text, cpf);
                else new StreamingIIRVFileWriter(text, all ? IIRVMessage.IncludeMessageMetadata.ALL_VECTORS : IIRVMessage.IncludeMessageMetadata.FIRST_VECTOR_ONLY).writeIIRVMessage(((IIRVEphemerisFile) java).getIIRV());
            } catch (IOException | RuntimeException e) {
                if (java instanceof IIRVEphemerisFile iirv && iirv.getIIRV().getVectors().stream().anyMatch(EphemerisFileParity::hasZero)) continue;
                text.replace(0, text.length(), "cannot be written");
                failure = e;
            }
            try { got = new String(rust.write(all), StandardCharsets.UTF_8); } catch (IOException e) {
                got = "cannot be written";
                if (failure != null) error(failure, ctx, "", false);
            }
            sameText(text.toString(), got);
        }
        if (java instanceof IIRVEphemerisFile iirv && iirv.getIIRV().getVectors().stream().noneMatch(EphemerisFileParity::hasZero)) {
            String got;
            try { got = rust.readable(); } catch (IOException e) { got = "cannot be written"; }
            sameText(iirv.getIIRV().getVectors().stream().flatMap(v -> v.toHumanReadableLines().stream()).collect(Collectors.joining("\n")), got);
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
            out.append('|').append(v.getMessageType().toEncodedString()).append('|').append(v.getMessageSource().toEncodedString()).append('|').append(v.getOriginatorRoutingIndicator().toEncodedString());
        }
        return out.toString();
    }

    static String header(CPFHeader h) {
        DateComponents day = h.getProductionEpoch();
        return Stream.of(h.getVersion(), h.getSource(), day.getYear() + "-" + day.getMonth() + "-" + day.getDay(), h.getProductionHour(), h.getSequenceNumber(),
            h.getSubDailySequenceNumber(), h.getName(), h.getIlrsSatelliteId(), h.getSic(), h.getNoradId(), h.getStep(), h.isCompatibleWithTIVs(), h.getTargetClass(),
            h.getRefFrameId(), h.getRotationalAngleType(), h.isCenterOfMassCorrectionApplied(), h.getTargetLocation(), h.getPrf(), h.getTranspTransmitDelay(),
            h.getTranspUtcOffset(), h.getTranspOscDrift(), h.getTranspClkRef(), h.getCenterOfMassOffset()).map(x -> Objects.toString(x, "")).collect(Collectors.joining(" "));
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
            if (s.getStart() != null) edges.add(s.getStart());
            if (s.getStop() != null) edges.add(s.getStop());
            if (!points.isEmpty()) edges.addAll(List.of(points.getFirst().getDate(), points.getLast().getDate(), points.get(random.nextInt(points.size())).getDate()));
        }
        if (edges.isEmpty()) return List.of(AbsoluteDate.J2000_EPOCH);
        for (AbsoluteDate d : edges.subList(0, Math.min(edges.size(), n))) dates.addAll(List.of(d, d.shiftedBy(1e-18), d.shiftedBy(-1e-18)));
        AbsoluteDate from = Collections.min(edges), to = Collections.max(edges);
        for (int i = 0; i < n; i++) {
            var points = segments.get(random.nextInt(segments.size())).getCoordinates();
            if (points.isEmpty()) continue;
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
        RuntimeException failure = null;
        try { p = java.get(); } catch (RuntimeException e) { failure = e; }
        boolean usable = true;
        try { rust.run(dates.size(), RustTles.epochs(arena, dates), out); } catch (IllegalArgumentException e) { usable = false; }
        same(what + " can be interpolated", p != null, usable);
        if (p == null && !usable) error(failure, ctx, "", false);
        if (p == null || !usable) return;
        for (int i = 0; i < dates.size(); i++) {
            PVCoordinates pv = null;
            try { pv = p.getPVCoordinates(dates.get(i), target); } catch (RuntimeException e) { failure = e; }
            if (pv != null && !accelerations) pv = new PVCoordinates(pv.getPosition(), pv.getVelocity(), Vector3D.NaN);
            state(what + " at " + dates.get(i), pv, out, 9L * i);
        }
        // the error of the last date without a state
        if (failure != null) error(failure, ctx, "", false);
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
        var segments = segments(java, rust);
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

    /** Both failed: compares the errors. */
    static void error(Exception java, RustContext in, String file, boolean strict) {
        String difference = RustErrors.difference(java, in, file, strict);
        if (difference != null && differ++ == 0) first = difference;
    }

    /** Compares one file; returns what happened to it. */
    static String compare(Input f, int n) {
        EphemerisFile<?, ?> java = null;
        String refused = null;
        RuntimeException failure = null;
        try { java = java(f); } catch (RuntimeException e) { failure = e; refused = String.valueOf(e.getMessage()).lines().findFirst().orElse("") + (e instanceof org.orekit.errors.OrekitException ? "" : " (" + e.getClass().getSimpleName() + ")"); }
        try (RustEphemerisFile rust = rust(f); Arena arena = Arena.ofConfined()) {
            if (java == null && f.format == Format.CPF && refused.contains("ArrayIndexOutOfBounds")) return "only Orekit refuses it: empty comment";
            if (java == null) {
                if (differ++ == 0) first = "only Orekit refuses it: " + refused;
                return "only Orekit refuses it: " + refused;
            }
            read(arena, java, rust);
            if (java instanceof Oem oem) write(oem, rust); else if (!(java instanceof STKEphemerisFile)) write(java, rust);
            // Orekit cannot sort points of which one has no date
            if (segments(java).stream().flatMap(s -> s.getCoordinates().stream()).allMatch(p -> p.getDate() != null)) states(arena, f, java, rust, n);
            return "read by both";
        } catch (IOException e) {
            if (java == null) { error(failure, ctx, f.name, f.format != Format.OEM); return "refused by both: " + e.getMessage(); }
            if (STRICTER.stream().noneMatch(e.getMessage()::contains) && differ++ == 0) first = "only Rust refuses it: " + e.getMessage();
            return "only Rust refuses it: " + e.getMessage();
        }
    }

    /** A file without the line whose number is the first one in a message. */
    static byte[] withoutLine(byte[] file, String message) { return withLine(file, message, ""); }

    /** The same with another text for the line, which has its own end. */
    static byte[] withLine(byte[] file, String message, String other) {
        List<String> lines = new ArrayList<>(List.of(new String(file, StandardCharsets.UTF_8).split("(?<=\n)|(?<=\r)(?!\n)")));
        lines.set(Integer.parseInt(message.replaceAll("(?s)\\D*(\\d+).*", "$1")) - 1, other);
        return String.join("", lines).getBytes(StandardCharsets.UTF_8);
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
        if (!numbers(100 * copies)) failed++;
        if (!madeUp(20 * copies)) failed++;
        if (!rearranged(files, 40 * copies)) failed++;
        System.out.println("orbit messages: " + RustErrors.compared());
        RustErrors.OTHER.values().forEach(System.out::println);
        System.out.printf("%,d messages written by both%n", written);
        System.out.printf("%,d orbit messages read like Orekit, but not strictly%n", noted);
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

    private static MemorySegment states(Arena arena, List<? extends TimeStampedPVCoordinates> points) {
        MemorySegment states = arena.allocate(88L * points.size(), 8);
        for (int i = 0; i < points.size(); i++) {
            TimeStampedPVCoordinates p = points.get(i);
            states.setAtIndex(JAVA_LONG, 11L * i, p.getDate().getSeconds());
            states.setAtIndex(JAVA_LONG, 11L * i + 1, p.getDate().getAttoSeconds());
            for (int k = 0; k < 6; k++) states.setAtIndex(JAVA_DOUBLE, 11L * i + 2 + k, (k < 3 ? p.getPosition() : p.getVelocity()).toArray()[k % 3]);
        }
        return states;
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
        RuntimeException failure = null;
        try { want = builder.buildEphemerisFile(points); } catch (RuntimeException e) { failure = e; }
        try (Arena arena = Arena.ofConfined(); RustEphemerisFile settings = rust(like)) {
            try (RustEphemerisFile got = settings.withStates(points.size(), states(arena, points))) {
                same("a message of states", want != null, true);
                if (want == null) return;
                write(want, got);
                read(arena, want, got);
                // from an ephemeris, whose states are rounded already
                var again = want.getIIRVEphemeris().getSegments().getFirst().getCoordinates();
                try (RustEphemerisFile other = settings.withStates(again.size(), states(arena, again))) {
                    for (boolean all : new boolean[] {false, true}) {
                        StringBuilder text = new StringBuilder();
                        new IIRVFileWriter(builder, all ? IIRVMessage.IncludeMessageMetadata.ALL_VECTORS : IIRVMessage.IncludeMessageMetadata.FIRST_VECTOR_ONLY).write(text, want);
                        sameText(text.toString(), new String(other.write(all), StandardCharsets.UTF_8));
                    }
                }
            } catch (IOException e) {
                same("a message of states", want == null ? "refused" : "made", "refused");
                if (failure != null) error(failure, ctx, "", false);
            }
        }
    }

    /** Files with numbers of all sizes, written again by both. */
    static boolean numbers(int lines) throws IOException {
        compared = differ = 0;
        for (Format format : List.of(Format.OEM, Format.CPF)) {
            String[] text = new String(large(format).text, StandardCharsets.UTF_8).split("\n");
            int from = 0;
            while (!text[from].startsWith("2016") && !text[from].startsWith("10 ")) from++;
            for (int i = from; i < from + lines; i++) {
                String[] words = text[i].split(" ");
                int k = words.length - (format == Format.OEM ? 6 : 3);
                StringBuilder line = new StringBuilder(String.join(" ", Arrays.copyOf(words, k)));
                for (int j = 0; j < (format == Format.OEM ? 9 : 3); j++) line.append(' ').append(number(format == Format.CPF));
                text[i] = line.toString();
            }
            Input f = new Input(format, "numbers", (String.join("\n", Arrays.copyOf(text, from + lines)) + (format == Format.CPF ? "\n99\n" : "\n")).getBytes(StandardCharsets.UTF_8));
            EphemerisFile<?, ?> java = java(f);
            try (RustEphemerisFile rust = rust(f)) { if (java instanceof Oem oem) write(oem, rust); else write(java, rust); }
        }
        System.out.printf("%s files with numbers of all sizes: %,d values, %,d differ%s%n", differ == 0 ? "PASS" : "FAIL", compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0;
    }

    static boolean chance(int n) { return random.nextInt(n) == 0; }
    @SafeVarargs static <T> T pick(T... all) { return all[random.nextInt(all.length)]; }

    /** A file whose parts are missing, repeated or in another order, or are not what was announced. */
    static Input rearranged(Input f) {
        List<String> lines = new ArrayList<>(new String(f.text, StandardCharsets.UTF_8).lines().toList());
        // an IIRV has two empty lines after each one
        int unit = f.format == Format.IIRV ? 3 : 1;
        while (lines.size() % unit > 0) lines.add("");
        Pattern border = Pattern.compile("[A-Z]+_(START|STOP)|</?[a-zA-Z]+>|H\\d.*|99|00.*|(BEGIN|END) .*|Ephemeris.*|CCSDS.*");
        for (int k = 0; k <= random.nextInt(3); k++) {
            int[] places = f.format == Format.IIRV ? IntStream.range(0, lines.size() / 3).map(i -> 3 * i).toArray()
                : IntStream.range(0, lines.size()).filter(i -> chance(12) || border.matcher(lines.get(i).trim()).matches()).toArray();
            if (places.length < 2) break;
            int a = places[random.nextInt(places.length)], b = places[Math.min(places.length - 1, random.nextInt(places.length))], from = Math.min(a, b), to = Math.min(lines.size(), Math.max(a, b) + unit);
            if (chance(2)) to = from + unit;
            List<String> part = List.copyOf(lines.subList(from, to));
            switch (random.nextInt(6)) {
                case 0, 1 -> lines.subList(from, to).clear();
                case 2 -> lines.addAll(to, part);
                case 3 -> { lines.subList(from, to).clear(); lines.addAll(unit * random.nextInt(lines.size() / unit + 1), part); }
                default -> special(f.format, lines, from);
            }
            if (lines.isEmpty()) break;
        }
        return new Input(f.format, f.name + ", rearranged", (String.join("\n", lines) + "\n").getBytes(StandardCharsets.UTF_8));
    }

    /** What only one format has. */
    static void special(Format format, List<String> lines, int at) {
        switch (format) {
            // points of another satellite: everything may follow a comment
            case CPF -> {
                String h2 = lines.stream().filter(l -> l.startsWith("H2 ")).findFirst().orElse("H2");
                if (chance(4)) lines.addAll(at, List.of(pick("H7 unknown", "10", "ZZ", " 10 0", "H1 CPF")));
                else for (int i = random.nextInt(1, 6); i > 0; i--) lines.addAll(random.nextInt(at, lines.size() + 1), List.of("00 another", h2.replace("1234567", pick("1234567", "7654321", "1111111")), "00 the points follow"));
            }
            case STK -> {
                if (chance(2)) lines.replaceAll(l -> l.startsWith("NumberOf") ? "NumberOfEphemerisPoints " + (chance(3) ? 0 : random.nextInt(30)) : l); else lines.set(at, lines.get(at) + pick(" 1.5", " x", " 1 2 3 4"));
            }
            case IIRV -> {
                // other types, sources, routings and ends, and checksums that are wrong
                for (int i = at; i < Math.min(lines.size(), at + 3 * random.nextInt(1, 20)); i += 3) {
                    String l = lines.get(i);
                    if (l.contains("GIIRV") && l.length() > 20) l = pick("03", "15", "XX", l.substring(0, 2)) + l.substring(2, 9) + pick("1", "0", "2") + l.substring(10) + pick("", "", "X");
                    // later vectors may begin with GIIRV
                    if (l.contains("GIIRV") && chance(3)) l = l.substring(l.indexOf("GIIRV"));
                    else if (l.startsWith("ITERM")) l = "ITERM " + pick("GCQU", "GAQD", "GAQD", "NONE");
                    else if (chance(6) && l.length() > 3) l = l.substring(0, l.length() - 3) + pick("000", "-01", "+25", "ABC");
                    lines.set(i, chance(30) ? pick("12", "0", "A") : l);
                }
            }
            default -> {
                if (lines.getFirst().startsWith("<?xml")) lines.removeIf(l -> l.matches(" *<C[XYZ]_.*") && chance(20));
                else if (chance(3)) {
                    // any of them, or an end and the next start
                    boolean pair = chance(2);
                    int[] marker = {0};
                    lines.removeIf(l -> l.startsWith("COVARIANCE_") && (pair ? marker[0]++ % 4 % 3 != 0 : chance(2)));
                }
                else lines.add(at, pick("META_START", "META_STOP", "COVARIANCE_START", "COVARIANCE_STOP", "COMMENT here", ""));
            }
        }
    }

    static boolean rearranged(List<Input> files, int count) throws IOException {
        compared = differ = 0;
        int shown = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        List<Input> vectors = files.stream().filter(f -> f.format == Format.IIRV && !f.name.matches("blank.*|missing.*") && f.text.length < 20_000).toList();
        for (int i = 0; i < count; i++) {
            Input f = rearranged(switch (i % 5) { case 0 -> oem(false); case 1 -> oem(true); case 2 -> stk(); case 3 -> cpf(); default -> vectors.get(random.nextInt(vectors.size())); });
            long before = differ;
            String outcome = compare(f, 5);
            outcomes.merge(f.format + " " + outcome.replaceAll("(?s): .*", "") + (outcome.startsWith("only") ? STRICTER.stream().filter(outcome::contains).findFirst().map(r -> " (" + r + ")").orElse("") : ""), 1, Integer::sum);
            if (differ > before && shown++ < 3) System.out.println(outcome + ", " + first + "\n" + new String(f.text, StandardCharsets.UTF_8));
        }
        boolean all = Stream.of(Format.values()).allMatch(f -> outcomes.getOrDefault(f + " read by both", 0) > count / 50);
        System.out.printf("%s rearranged files: %s; %,d values, %,d differ%s%n", differ == 0 && all ? "PASS" : "FAIL", outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0 && all;
    }

    /** Files with settings that the others do not have. */
    static boolean madeUp(int count) throws IOException {
        compared = differ = 0;
        Map<String, Integer> outcomes = new TreeMap<>();
        for (int i = 0; i < count; i++) {
            Input f = switch (i % 4) { case 0 -> oem(false); case 1 -> oem(true); case 2 -> stk(); default -> cpf(); };
            // other blanks between the words of some lines, among them the vertical tab
            if (chance(3)) {
                String text = new String(f.text, StandardCharsets.UTF_8), blank = pick("\t", "\u000b", "\f", " \u000b ");
                f = new Input(f.format, f.name, Pattern.compile("(?<=[0-9]) +(?=[-+.0-9])").matcher(text).replaceAll(m -> chance(20) ? blank : m.group()).getBytes(StandardCharsets.UTF_8));
            }
            long before = differ;
            String outcome = compare(f, 5);
            outcomes.merge(f.format + " " + outcome.replaceAll("(?s): .*", ""), 1, Integer::sum);
            if (differ > before && before == 0) System.out.println(new String(f.text, StandardCharsets.UTF_8));
        }
        boolean all = Stream.of(Format.OEM, Format.STK, Format.CPF).allMatch(f -> outcomes.getOrDefault(f + " read by both", 0) > 0);
        System.out.printf("%s made-up files: %s; %,d values, %,d differ%s%n", differ == 0 && all ? "PASS" : "FAIL", outcomes, compared, differ, differ == 0 ? "" : "; first: " + first);
        return differ == 0 && all;
    }

    /** A number in one of the forms that Java reads. */
    static String form(double x) {
        String s = String.format(Locale.US, pick("%.3f", "%.6f", "%.12f", "%.0f", "%e", "%.9E"), x);
        return switch (random.nextInt(24)) { case 0 -> s + pick("d", "D", "f", "F"); case 1 -> s.replaceFirst("^(-?)0\\.", "$1."); case 2 -> s.contains(".") ? s : s + "."; case 3 -> s.startsWith("-") ? s : "+" + s; default -> s; };
    }

    static Input oem(boolean xml) {
        StringBuilder b = new StringBuilder(xml ? "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<oem id=\"CCSDS_OEM_VERS\" version=\"3.0\">\n<header>\n" : "CCSDS_OEM_VERS = 3.0\n");
        BiConsumer<String, Object> put = (key, value) -> { if (xml) b.append("<%s>%s</%s>\n".formatted(key, value, key)); else b.append(key.equals("COMMENT") ? "COMMENT " + value : key + " = " + value).append('\n'); };
        BiConsumer<String, String> part = (tag, line) -> { if (xml) { if (!tag.isEmpty()) b.append('<').append(tag).append(">\n"); } else if (!line.isEmpty()) b.append(line).append('\n'); };
        if (chance(3)) put.accept("COMMENT", "made up");
        put.accept("CREATION_DATE", "2024-01-01T00:00:00"); put.accept("ORIGINATOR", "TEST");
        if (chance(2)) put.accept("MESSAGE_ID", "ID 1");
        part.accept("/header", ""); part.accept("body", "");
        AbsoluteDate zero = new AbsoluteDate(chance(4) ? 2016 : random.nextInt(1975, 2030), 12, 31, 23, 58, 0.0, TimeScalesFactory.getUTC());
        String system = pick("UTC", "TAI", "GPS", "TT", "UTC"), id = pick("UNKNOWN", "2020-001A"), name = pick("SAT", "OTHER");
        TimeScale scale = switch (system) { case "TAI" -> TimeScalesFactory.getTAI(); case "GPS" -> TimeScalesFactory.getGPS(); case "TT" -> TimeScalesFactory.getTT(); default -> TimeScalesFactory.getUTC(); };
        // XML with units for some files, which now and then do not fit
        boolean units = chance(2), strange = chance(3);
        String wrong = chance(8) ? pick("km", "km/s", "km**2/s", "km/s**2", "km**2") : null;
        BiConsumer<String, String> number = (key, value) -> {
            int rates = key.length() - key.replace("_D", "").length() >> 1;
            String own = key.startsWith("C") ? rates == 0 ? "km**2" : rates == 1 ? "km**2/s" : "km**2/s**2" : key.contains("DDOT") ? "km/s**2" : rates > 0 ? "km/s" : "km";
            if (strange) own = pick(own, own.replace("km", "m"), own.replace("km", "cm"), own.replace("km", "Mm"), own.replace("/s", "/min"), own.replace("km", "m").replace("/s", "/h"), own.replace("**", "^"));
            if (units) b.append("<%s units=\"%s\">%s</%s>\n".formatted(key, wrong != null && chance(40) ? wrong : own, value, key)); else put.accept(key, value);
        };
        Function<AbsoluteDate, String> at = d -> d.getComponents(scale).toStringWithoutUtcOffset();
        String center = chance(6) ? pick("MARS", "SUN", "") : "EARTH", frame = pick("GCRF", "ICRF", "EME2000", "J2000", "TEME", "ITRF2014", "TOD");
        for (int s = random.nextInt(1, 5); s > 0; s--) {
            if (chance(4)) { id = pick("UNKNOWN", "2020-001A", "2020-002B"); name = pick("SAT", "OTHER", "2020-001A"); }
            int n = random.nextInt(1, 14);
            double step = pick(1.0, 60.0, 7.5);
            // segments after each other, at the same start, or in another order
            AbsoluteDate from = zero.shiftedBy(chance(3) ? 0 : 60 * random.nextInt(10));
            part.accept("segment", ""); part.accept("metadata", "META_START");
            if (chance(4)) put.accept("COMMENT", "about it");
            put.accept("OBJECT_NAME", name); put.accept("OBJECT_ID", id); put.accept("CENTER_NAME", center); put.accept("REF_FRAME", frame);
            if (chance(4)) put.accept("REF_FRAME_EPOCH", at.apply(zero.shiftedBy(-1000.25)));
            put.accept("TIME_SYSTEM", system); put.accept("START_TIME", at.apply(from));
            if (chance(3)) put.accept("USEABLE_START_TIME", at.apply(from.shiftedBy(step * random.nextInt(2))));
            if (chance(3)) put.accept("USEABLE_STOP_TIME", at.apply(from.shiftedBy(step * (n - 1 - random.nextInt(2)))));
            put.accept("STOP_TIME", at.apply(from.shiftedBy(step * (n - 1))));
            if (!chance(4)) { put.accept("INTERPOLATION", pick("HERMITE", "LAGRANGE", "LINEAR", "PROPAGATE")); if (!chance(4)) put.accept("INTERPOLATION_DEGREE", pick(0, 1, 2, 3, 5, 7, n - 1, n)); }
            part.accept("/metadata", "META_STOP"); part.accept("data", "");
            if (chance(3)) put.accept("COMMENT", "about  the states");
            int columns = pick(6, 6, 9, 9, -1), wrongRow = chance(12) ? random.nextInt(n) : -1;
            for (int i = 0; i < n; i++) {
                String[] keys = {"EPOCH", "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT", "X_DDOT", "Y_DDOT", "Z_DDOT"};
                int most = i == wrongRow ? pick(5, 7, 8) : columns > 0 ? columns : pick(6, 9);
                part.accept("stateVector", "");
                StringBuilder line = new StringBuilder(at.apply(from.shiftedBy(step * i)));
                if (xml) put.accept(keys[0], line);
                for (int k = 1; k <= most; k++) { String x = form(random.nextDouble(-1, 1) * (k < 4 ? 40000 : k < 7 ? 10 : 0.01)); if (xml) number.accept(keys[k], x); else line.append(' ').append(x); }
                part.accept("/stateVector", line.toString());
            }
            int covariances = random.nextInt(3);
            if (covariances > 0) part.accept("", "COVARIANCE_START");
            for (int c = 0; c < covariances; c++) {
                part.accept("covarianceMatrix", "");
                if (chance(4)) put.accept("COMMENT", "about the covariance");
                put.accept("EPOCH", at.apply(from.shiftedBy(c)));
                if (chance(2)) put.accept("COV_REF_FRAME", pick("RTN", "TNW", "EME2000", "SC_BODY_1", "LVLH", "TNW_INERTIAL", "STARTRACKER_2", "QSW", "SC BODY 1", "GYRO FRAME 3", "star tracker 1"));
                String[] keys = {"X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"};
                for (int i = 0; i < 6; i++) {
                    // another covariance starts within this one, which only the Rust code refuses
                    if (i == 3 && chance(30)) put.accept("EPOCH", at.apply(from));
                    StringBuilder line = new StringBuilder();
                    for (int k = 0; k <= i; k++) { String x = form(random.nextDouble(-1, 1) * 1e-3); if (xml) number.accept("C" + keys[i] + "_" + keys[k], x); else line.append(k > 0 ? " " : "").append(x); }
                    part.accept("", line.toString());
                }
                part.accept("/covarianceMatrix", "");
            }
            if (covariances > 0) part.accept("", "COVARIANCE_STOP");
            part.accept("/data", ""); part.accept("/segment", "");
        }
        part.accept("/body", ""); part.accept("/oem", "");
        return new Input(Format.OEM, "made-up " + (xml ? "XML" : "text"), b.toString().getBytes(StandardCharsets.UTF_8));
    }

    static Input stk() {
        int n = random.nextInt(1, 30), rows = random.nextInt(1, 4);
        StringBuilder b = new StringBuilder(pick("stk.v.12.0", "stk.v.4.3", "STK.V.11.10") + "\nBEGIN Ephemeris\n");
        List<String> h = new ArrayList<>();
        h.add("ScenarioEpoch " + String.format("%02d %s %d %02d:%02d:%s", random.nextInt(1, 29), pick("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec", "sep", "OCT"), random.nextInt(1975, 2030), random.nextInt(24), random.nextInt(60),
            pick("00", "00.000", "59.999883", "30.5")));
        if (!chance(4)) h.add("NumberOfEphemerisPoints " + n);
        if (!chance(3)) h.add("InterpolationSamplesM1 " + random.nextInt(0, 9));
        if (chance(2)) h.add("InterpolationMethod " + pick("Lagrange", "Hermite"));
        if (chance(2)) h.add("CentralBody Earth");
        if (!chance(5)) h.add(pick("CoordinateSystem ", "coordinatesystem   ") + pick("ICRF", "Inertial", "INERTIAL", "J2000", "Fixed", "TEMEOfDate", "TrueOfDate", "MeanOfDate"));
        if (chance(2)) h.add("DistanceUnit " + pick("Meters", "Kilometers", "kilometers"));
        double step = pick(1.0, 60.0, 0.1);
        double[] times = new double[n];
        // boundaries with one point or with two of the same time, which may also be the first or the last point
        List<Integer> bounds = new ArrayList<>();
        for (int i = 0, k = 0; i < n; i++, k++) {
            if (i > 0 && bounds.contains(i - 1) && chance(2)) k--;
            times[i] = step * k;
            if (chance(6)) bounds.add(i);
        }
        if (!bounds.isEmpty()) h.add("BEGIN SegmentBoundaryTimes\n" + bounds.stream().map(i -> times[i] + "\n").collect(Collectors.joining()) + "END SegmentBoundaryTimes");
        Collections.shuffle(h, new Random(random.nextLong()));
        for (String l : h) b.append(l).append('\n').append(chance(6) ? "# a comment\n\n" : "");
        b.append(List.of("EphemerisTimePos", "EphemerisTimePosVel", "EphemerisTimePosVelAcc").get(rows - 1)).append(chance(6) ? " # comment\n" : "\n");
        for (int i = 0; i < n; i++) {
            b.append(times[i]);
            for (int k = 0; k < 3 * rows; k++) b.append(' ').append(form(random.nextDouble(-1, 1) * (k < 3 ? 1e7 : k < 6 ? 8e3 : 10)));
            b.append('\n');
        }
        return new Input(Format.STK, "made-up STK", b.append("END Ephemeris\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    static Input cpf() {
        int version = random.nextInt(1, 3), n = random.nextInt(1, 30), year = chance(3) ? 2016 : random.nextInt(1975, 2030);
        StringBuilder b = new StringBuilder(String.format("H1 CPF  %d  TST %d 12 %2d %2d  %d %ssat %s%n", version, year, random.nextInt(1, 32), random.nextInt(24), random.nextInt(9999), version == 2 ? random.nextInt(9) + " " : "", pick("", "NONE")));
        if (chance(4)) b.append("00 a comment\n");
        b.append(String.format("H2  1234567 7646    43564 %d 12 31 23 %d  0 %d  1  1  0 %d  0 %5d %d %d %2d %d %d%s%n", year, random.nextInt(60), year + 1, random.nextInt(60), pick(0, 60, 240, -60, 99999),
            random.nextInt(3), random.nextInt(-1, 3), random.nextInt(4), random.nextInt(2), random.nextInt(3), version == 2 ? " " + random.nextInt(9) : ""));
        if (chance(3)) b.append("H3 unused\n");
        if (chance(2)) b.append("H4 ").append(form(random.nextDouble(1e4))).append(' ').append(form(random.nextDouble(1e3))).append(' ').append(form(random.nextDouble(-1e3, 1e3))).append(' ').append(form(random.nextDouble(-1e3, 1e3))).append(version == 2 ? " " + form(random.nextDouble(1e3)) : "").append('\n');
        if (chance(2)) b.append("H5 ").append(form(random.nextDouble(-5, 5))).append('\n');
        b.append("H9\n");
        int day = new DateComponents(year, 12, 31).getMJD();
        double step = pick(1.0, 60.0, 0.5), start = pick(86400 - 5 * step, 86395.25, 86399.0, 0.0, 86400.0, 86400.5);
        boolean leap = year == 2016 && chance(2);
        for (int i = 0; i < n; i++) {
            double second = start + step * i, length = leap ? 86401 : 86400;
            // the second before midnight may also be called the first one after it, and the other way round
            int k = second >= length && !(chance(3) && second < 86401) ? 1 : 0;
            b.append(String.format(Locale.US, "10 0 %d %.6f %d", day + k, second - k * length, random.nextInt(-1, 2)));
            for (int j = 0; j < 3; j++) b.append(' ').append(form(random.nextDouble(-1e7, 1e7)));
            b.append('\n');
            if (chance(3)) b.append("20 0 ").append(form(random.nextDouble(-1e4, 1e4))).append(' ').append(form(random.nextDouble(-1e4, 1e4))).append(' ').append(form(random.nextDouble(-1e4, 1e4))).append('\n');
            if (chance(12)) b.append(chance(20) ? "00\n" : pick("00 with 00 in it\n", "00 text\n"));
            if (chance(12)) b.append("30 0 1 2 3 4\n");
        }
        return new Input(Format.CPF, "made-up CPF", b.append("99\n").toString().getBytes(StandardCharsets.UTF_8));
    }

    /** Any number, or one that is a special case when the shortest text for it is looked for. */
    static double number(boolean small) {
        double sign = random.nextBoolean() ? 1 : -1;
        if (small) return sign * random.nextDouble() * Math.pow(10, random.nextInt(-9, 12));
        double x = switch (random.nextInt(8)) {
            case 0 -> Double.longBitsToDouble(random.nextLong());
            case 1 -> Math.scalb(1.0, random.nextInt(-1074, 1024));
            case 2 -> Math.pow(10, random.nextInt(-323, 309)) * (1 + random.nextInt(-3, 4) * 1.1e-16);
            case 3 -> random.nextLong(1L << 53) * Math.pow(5, random.nextInt(24));
            case 4 -> random.nextLong(1L << random.nextInt(1, 53)) * Math.scalb(1.0, random.nextInt(-70, 70));
            case 5 -> random.nextInt(1, chance(2) ? 10 : 1000) * Math.pow(10, random.nextInt(-8, 12));
            // large ones whose text ends exactly in the middle
            case 7 -> chance(4) ? pick(2.471575475500928e19, 5.467295000792064e20, 3.222546168157056e19, 4.943150951001856e19, 3.597475382343552e19, 7.081676875140864e19, 5.157211246922752e20) : random.nextDouble();
            case 6 -> random.nextInt(8) == 0 ? sign * 0.0 : random.nextInt(1, 100) * Double.MIN_VALUE;
            default -> random.nextDouble() * Math.pow(10, random.nextInt(-5, 9));
        };
        return Double.isFinite(x) ? sign * x : sign * Double.MAX_VALUE;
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
