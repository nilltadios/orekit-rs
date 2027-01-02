package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.Stream;
import org.hipparchus.geometry.euclidean.threed.RotationOrder;
import org.orekit.files.ccsds.ndm.ParsedUnitsBehavior;
import org.orekit.files.ccsds.ndm.adm.acm.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** CCSDS messages read in Rust, as {@code KEY = value} text or XML, with the values that Orekit's parsers find. An NDM holds other messages. */
public final class RustCcsds implements AutoCloseable {
    public enum Kind { OPM, OMM, CDM, TDM, AEM, APM, OCM, ACM, NDM, OEM }

    /**
     * Part of a message, such as "header", "metadata" or "covariance", with its values by key, in SI units and radians.
     * Every segment starts with its metadata.
     */
    public record Section(String name, List<String> comments, Map<String, String> values) {
        private String of(String key, String sorts) {
            String v = values.get(key);
            return v == null || sorts.indexOf(v.charAt(0)) < 0 ? null : v.substring(2);
        }
        /** NaN if there is none. */
        public double number(String key) {
            String v = of(key, "n");
            return v == null ? Double.NaN : real(v);
        }
        public double[] numbers(String key) {
            String v = of(key, "N");
            return v == null ? null : words(v).mapToDouble(Section::real).toArray();
        }
        public Integer integer(String key) {
            String v = of(key, "i");
            return v == null ? null : Integer.valueOf(v);
        }
        public int[] integers(String key) {
            String v = of(key, "I");
            return v == null ? null : words(v).mapToInt(Integer::parseInt).toArray();
        }
        public Boolean flag(String key) {
            String v = of(key, "b");
            return v == null ? null : Boolean.valueOf(v);
        }
        public AbsoluteDate date(String key) {
            String v = of(key, "d");
            return v == null ? null : RustGnssFiles.date(Long.parseLong(v.split(" ")[0]), Long.parseLong(v.split(" ")[1]));
        }
        /** A text, or the name of a frame or centre. */
        public String text(String key) {
            String v = of(key, "tfc");
            return v == null || values.get(key).startsWith("t") ? v : v.substring(1);
        }
        public List<String> texts(String key) {
            String v = of(key, "T");
            return v == null ? null : List.of(v.split("\n", -1));
        }
        private static Stream<String> words(String v) { return Arrays.stream(v.split(" ")).filter(w -> !w.isEmpty()); }
        private static double real(String bits) { return Double.longBitsToDouble(Long.parseUnsignedLong(bits, 16)); }
    }

    private static final MethodHandle NEW = Native.bind("orekit_rs_ccsds_new",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_ccsds_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle TEXT = Native.bind("orekit_rs_ccsds_text", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final MethodHandle WRITE = Native.bind("orekit_rs_ccsds_write", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle LENGTH = Native.bind("orekit_rs_ccsds_text_length", FunctionDescriptor.of(JAVA_LONG, ADDRESS));
    private static final MethodHandle TAKE = Native.bind("orekit_rs_ccsds_text_take", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS));
    private static final MethodHandle TABLE = Native.bind("orekit_rs_ccsds_table", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle ATTITUDE = Native.bind("orekit_rs_ccsds_attitude", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_ccsds_states", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_DOUBLE, JAVA_DOUBLE, ADDRESS));
    private static final MethodHandle SATELLITE = Native.bind("orekit_rs_ccsds_satellite", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle SGP4 = Native.bind("orekit_rs_ccsds_sgp4", FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private static final MethodHandle ELEMENTS = Native.bind("orekit_rs_ccsds_elements", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    /** The numbers that an ACM would give for a motion, as {@code toRawElements} of both kinds; null if a kind has none. */
    public static double[] elements(AttitudeElementsType kind, RateElementsType rate, RotationOrder order, double[] motion) {
        byte[] names = (kind.name() + "|" + rate.name() + "|" + order.name()).getBytes(StandardCharsets.US_ASCII);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(JAVA_DOUBLE, 13);
            int n = (int) ELEMENTS.invokeExact(arena.allocateFrom(JAVA_BYTE, names), (long) names.length, arena.allocateFrom(JAVA_DOUBLE, motion), out);
            return n < 0 ? null : out.asSlice(0, 8L * n).toArray(JAVA_DOUBLE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static final MethodHandle PART = Native.bind("orekit_rs_ccsds_part", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle KIND = Native.bind("orekit_rs_ccsds_kind", FunctionDescriptor.of(JAVA_INT, ADDRESS));
    private static final MethodHandle EPHEMERIS = Native.bind("orekit_rs_ccsds_ephemeris", FunctionDescriptor.of(ADDRESS, ADDRESS));

    private final RustContext context;
    private final AbsoluteDate mission;
    final MemorySegment handle;
    /** Whether this is a message within another one, which holds it. */
    private final boolean part;

    /**
     * Reads a message.
     * @param mu gravitational parameter (m³/s²) for messages that give none; NaN refuses such messages
     * @param mass mass (kg) for messages that give none
     * @throws IOException if the message is malformed or needs something that is not supported; the text says which
     */
    public RustCcsds(RustContext context, Kind kind, byte[] file, double mu, double mass) throws IOException { this(context, kind, file, mu, mass, null); }

    /**
     * Reads a message, which may have dates in UT1 or GMST if the context includes tides, as Orekit has them there.
     * @param mission date from which MET, MRT and SCLK and all dates that are numbers of seconds count, or null; OCM and ACM have their own one, and TDM and CDM none
     */
    public RustCcsds(RustContext context, Kind kind, byte[] file, double mu, double mass, AbsoluteDate mission) throws IOException { this(context, kind, file, mu, mass, mission, null); }

    /** The same, read as {@code how} says; strictly if it is {@code null}. */
    public RustCcsds(RustContext context, Kind kind, byte[] file, double mu, double mass, AbsoluteDate mission, RustReading how) throws IOException {
        this(context, kind, file, mu, mass, mission, how, ParsedUnitsBehavior.CONVERT_COMPATIBLE, "", null);
    }

    /**
     * The same with units as said, and with changes to the message.
     * @param changes a line for each key that is not read as it is: the key, alone if it is left out, or with the key that is read instead and maybe a value, between tabs
     * @param gm gravitational parameters (m³/s²) of the bodies in the order of {@code bodies::Center}, for messages that give none if {@code mu} is NaN too, or null
     */
    public RustCcsds(RustContext context, Kind kind, byte[] file, double mu, double mass, AbsoluteDate mission, RustReading how, ParsedUnitsBehavior units, String changes, double[] gm)
        throws IOException {
        this.context = context;
        this.mission = mission;
        this.part = false;
        String error = null;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
            byte[] lines = changes.getBytes(StandardCharsets.UTF_8);
            MemorySegment known = gm == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_DOUBLE, gm);
            handle = (MemorySegment) NEW.invokeExact(context.handle, kind.ordinal(), mu, mass, date(arena, mission), known, arena.allocateFrom(JAVA_BYTE, file), (long) file.length,
                units.ordinal(), arena.allocateFrom(JAVA_BYTE, lines), (long) lines.length, message, message.byteSize(), length, RustReading.handle(how));
            if (handle.address() == 0) error = new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error != null) throw new IOException(error);
    }

    /** A date in the memory of Rust; no address if there is none. */
    static MemorySegment date(Arena arena, AbsoluteDate date) { return date == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_LONG, date.getSeconds(), date.getAttoSeconds()); }

    private RustCcsds(RustContext context, MemorySegment handle, AbsoluteDate mission) {
        this.context = context;
        this.mission = mission;
        this.handle = handle;
        this.part = true;
    }

    MemorySegment handle() { return handle; }
    MemorySegment mission(Arena arena) { return date(arena, mission); }

    /** The messages in an NDM, usable until that is closed; none for other messages. */
    public List<RustCcsds> messages() {
        List<RustCcsds> messages = new ArrayList<>();
        try {
            for (MemorySegment m; (m = (MemorySegment) PART.invokeExact(handle, (long) messages.size())).address() != 0; ) messages.add(new RustCcsds(context, m, mission));
        } catch (Throwable t) { throw new IllegalStateException(t); }
        return messages;
    }

    public Kind kind() {
        try { return Kind.values()[(int) KIND.invokeExact(handle)]; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The segments of an OEM, to be closed on their own; of all else, this has only the header of such a message. */
    public RustEphemerisFile ephemeris() {
        MemorySegment copy;
        try { copy = (MemorySegment) EPHEMERIS.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (copy.address() == 0) throw new IllegalArgumentException("not an OEM");
        return new RustEphemerisFile(context, copy, mission);
    }

    /** Takes over a text from Rust, or throws the error that is there instead. */
    static byte[] take(MemorySegment made) throws IOException {
        byte[] text;
        long length;
        try (Arena arena = Arena.ofConfined()) {
            length = (long) LENGTH.invokeExact(made);
            MemorySegment out = arena.allocate(length < 0 ? -1 - length : length);
            TAKE.invokeExact(made, out);
            text = out.toArray(JAVA_BYTE);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (length < 0) throw new IOException(new String(text, StandardCharsets.UTF_8));
        return text;
    }

    /** Everything in the message except long tables. */
    public List<Section> sections() {
        List<Section> sections = new ArrayList<>();
        try {
            for (String line : new String(take((MemorySegment) TEXT.invokeExact(handle)), StandardCharsets.UTF_8).split("\n")) {
                if (line.startsWith("[")) sections.add(new Section(line.substring(1, line.length() - 1), new ArrayList<>(), new LinkedHashMap<>()));
                else if (line.startsWith("#")) sections.getLast().comments.add(plain(line.substring(1)));
                else sections.getLast().values.put(plain(line.substring(0, line.indexOf('='))), plain(line.substring(line.indexOf('=') + 1)));
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
        return sections;
    }

    /** Lines of keys and values, or XML, where numbers may have the names of their units. */
    public enum Style {
        TEXT, XML, XML_WITH_UNITS, TEXT_WITH_UNITS;

        /** Where units begin in a text that has them, otherwise whether there are any. */
        public int column() { return this == TEXT_WITH_UNITS ? 45 : this == XML_WITH_UNITS ? 1 : 0; }
        public boolean isText() { return this == TEXT || this == TEXT_WITH_UNITS; }
    }

    /**
     * The message with the same bytes as Orekit writes.
     * @param offset dates of an OCM or ACM up to this time (s) from its EPOCH_TZERO, or of an OPM, OMM, OEM, AEM or APM from the date of the mission, are written as seconds from it
     * @throws IOException if something is missing that must be there, or the message cannot be written in this style
     */
    public String write(Style style, double offset) throws IOException {
        try (Arena arena = Arena.ofConfined()) { return new String(take((MemorySegment) WRITE.invokeExact(context.handle, handle, style.ordinal(), offset, mission(arena))), StandardCharsets.UTF_8); }
        catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Table of a message in the memory of Rust, usable until the message is closed.
     * @param epochs seconds and attoseconds for each row
     * @param kinds place of the kind of each observation in Orekit's enumeration, or null
     * @param values as many numbers per row as the width says
     */
    public record Table(long rows, int width, MemorySegment epochs, MemorySegment kinds, MemorySegment values) {
        public AbsoluteDate date(long row) { return RustGnssFiles.date(epochs.getAtIndex(JAVA_LONG, 2 * row), epochs.getAtIndex(JAVA_LONG, 2 * row + 1)); }
        public double value(long row, int column) { return values.getAtIndex(JAVA_DOUBLE, row * width + column); }
    }

    /** The observations or attitudes of the segments of a TDM, AEM or APM, or the trajectories, covariances and manoeuvres of an OCM, or the attitudes and
     * covariances of an ACM followed by the same attitudes as motions (none if Orekit cannot convert them); null if there are not so many tables. */
    public Table table(int i) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(40, 8);
            if ((int) TABLE.invokeExact(handle, (long) i, out) != 0) return null;
            long rows = out.getAtIndex(JAVA_LONG, 0), width = out.getAtIndex(JAVA_LONG, 1);
            MemorySegment kinds = out.get(ADDRESS, 24);
            return new Table(rows, (int) width, out.get(ADDRESS, 16).reinterpret(16 * rows), kinds.address() == 0 ? null : kinds.reinterpret(rows),
                out.get(ADDRESS, 32).reinterpret(8 * rows * width));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static String plain(String escaped) { return escaped.indexOf('\\') < 0 ? escaped : escaped.translateEscapes(); }

    /**
     * Propagates the mean elements of an OMM with the SGP4 model.
     * @param out 6 values per date: position (m) and velocity in the TEME frame, NaN where the model fails
     */
    public void sgp4(long n, MemorySegment epochs, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 48 * n) throw new IllegalArgumentException("buffer too small");
        int error;
        try { error = (int) SGP4.invokeExact(context.handle, handle, n, epochs, out); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error != 0) throw new IllegalArgumentException("the message has no elements for SGP4");
    }

    /**
     * Attitudes of a satellite of an AEM or ACM, interpolated as Orekit does.
     * @param satellite its OBJECT_ID, or OBJECT_NAME if that is "UNKNOWN" or for an ACM
     * @param out 10 values per date: quaternion with the scalar part first, rotation rate (rad/s) and acceleration, NaN
     *            where the message has no data
     */
    public void attitudes(String satellite, long n, MemorySegment epochs, MemorySegment out) {
        if (epochs.byteSize() < 16 * n || out.byteSize() < 80 * n) throw new IllegalArgumentException("buffer too small");
        int error;
        try (Arena arena = Arena.ofConfined()) {
            byte[] name = satellite.getBytes(StandardCharsets.UTF_8);
            error = (int) ATTITUDE.invokeExact(handle, arena.allocateFrom(JAVA_BYTE, name), (long) name.length, n, epochs, out);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (error != 0) throw new IllegalArgumentException("no attitudes for " + satellite);
    }

    /** Positions, velocities and accelerations (SI) of trajectory number {@code i} of an OCM, NaN where Orekit refuses the elements; radius and flattening of the body are for geodetic coordinates. */
    public double[][] states(int i, double radius, double flattening) {
        try (Arena arena = Arena.ofConfined()) {
            int rows = (int) table(i).rows();
            MemorySegment out = arena.allocate(72L * rows, 8);
            if ((int) STATES.invokeExact(handle, (long) i, radius, flattening, out) != 0) throw new IllegalArgumentException("no trajectory " + i);
            double[][] states = new double[rows][9];
            for (int k = 0; k < rows; k++) MemorySegment.copy(out, JAVA_DOUBLE, 72L * k, states[k], 0, 9);
            return states;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The name of the satellite of an OCM or ACM. */
    public String satellite() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(10_000);
            long n = (long) SATELLITE.invokeExact(handle, out, out.byteSize());
            return new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    @Override public void close() {
        if (part) return;
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
