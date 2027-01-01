package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.frames.ITRFVersion;
import org.orekit.gnss.*;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

import static java.lang.foreign.ValueLayout.*;

/**
 * Files with GNSS observations and what goes with them, read in Rust with the results of {@code RinexObservationParser},
 * {@code HatanakaCompressFilter}, {@code RinexClockParser}, {@code AntexLoader}, {@code SinexParser}
 * {@code SinexBiasParser} and {@code RinexNavigationParser}.
 */
public final class RustGnssFiles implements AutoCloseable {
    /** Kinds of files, in the order of the Rust side. Observations can be plain or Hatanaka compressed. */
    public enum Kind { OBSERVATIONS, CLOCKS, ANTENNAS, STATIONS, BIASES, NAVIGATION }

    /**
     * Tables of observation files. {@code EPOCHS} has 32 bytes for each epoch: date (seconds and attoseconds since 2000-01-01T12:00:00 TAI, longs),
     * receiver clock offset (double), first row (int) and flag (byte). {@code EVENTS} has line, flag and number of lines (ints). {@code SATELLITES}
     * has the letter of the system (byte) and the number (short, at byte 2) for each row, that is for one satellite at one epoch. {@code STARTS}
     * says where the values of a row start (ints, one more than rows). {@code VALUES} are doubles; {@code FLAGS} bytes with 16 times the loss of
     * lock indicator plus the signal strength.
     */
    public enum Observations { EPOCHS, EVENTS, SATELLITES, STARTS, VALUES, FLAGS }

    /**
     * Tables of clock files. {@code LINES} has 32 bytes for each line: date as above, index of its first value (int), index of the clock (int),
     * type in the order AR, AS, CR, DR and number of values (bytes). {@code VALUES} are doubles.
     */
    public enum Clocks { LINES, VALUES }

    /**
     * Tables of navigation files: the messages as in {@link RustGnss}, and for each its details. {@code DETAILS} has 96 bytes: 11 ints (issue of the clock, L2 codes and
     * P flag, fit interval, four indices of accuracy, flags, kind of BeiDou orbit, monitoring index), 4 unused bytes, and six corrections between signals (doubles).
     * {@code GLONASS_DETAILS} has status and health flags (ints), group delay difference and accuracy (doubles); {@code SBAS_DETAILS} accuracy (double),
     * issue of data (int) and 4 unused bytes.
     */
    public enum Navigation { BROADCASTS, GLONASS, SBAS, DETAILS, GLONASS_DETAILS, SBAS_DETAILS }

    /** Combinations of observations, as made by {@code MeasurementCombinationFactory}. */
    public enum Combination { GEOMETRY_FREE, IONOSPHERE_FREE, NARROW_LANE, WIDE_LANE, MELBOURNE_WUBBENA, PHASE_MINUS_CODE, GRAPHIC }

    private static final MethodHandle READ = Native.bind("orekit_rs_gnss_file_read",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gnss_file_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle DESCRIBE = Native.bind("orekit_rs_gnss_file_describe", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle TABLE = Native.bind("orekit_rs_gnss_file_table", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle HATANAKA = Native.bind("orekit_rs_hatanaka", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle OFFSETS = Native.bind("orekit_rs_clock_offsets",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle VARIATIONS = Native.bind("orekit_rs_antenna_variations",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FIND = Native.bind("orekit_rs_antenna_find", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_BYTE, JAVA_INT, JAVA_LONG, JAVA_LONG));
    private static final MethodHandle SINEX_FIND = Native.bind("orekit_rs_sinex_find", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_LONG, JAVA_LONG));
    private static final MethodHandle CHANGES = Native.bind("orekit_rs_sinex_like_orekit", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle EOP = Native.bind("orekit_rs_context_sinex",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_INT, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle SPLICE = Native.bind("orekit_rs_clock_splice", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, JAVA_DOUBLE, ADDRESS, JAVA_LONG));
    private static final MethodHandle COMBINE = Native.bind("orekit_rs_combinations",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, JAVA_LONG, JAVA_LONG, ADDRESS, JAVA_LONG));

    private static final MethodHandle SET_VERSION = Native.bind("orekit_rs_gnss_file_set_version", FunctionDescriptor.ofVoid(ADDRESS, JAVA_DOUBLE));
    private static final MethodHandle SET_RECEIVER = Native.bind("orekit_rs_gnss_file_set_receiver", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle WRITE = Native.bind("orekit_rs_gnss_file_write",
        FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle FREE_TEXT = Native.bind("orekit_rs_text_free", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG));

    /**
     * Types of observations, time scales of the observations of a satellite system, and time systems of clock files that a program defines itself, by the names in the
     * file. They take the place of the functions that {@code RinexObservationParser}, {@code RinexObservationWriter} and {@code RinexClockParser} can be given; as for those, nothing
     * else is known then, so {@code PredefinedObservationType} and the like have to be in the maps if they are wanted. A file with a name that is missing cannot be read.
     *
     * <p>Names of types have at most three characters, and those of signals three; two signals with the same name are the same. A time scale is a constant offset, UTC or that
     * of GLONASS.
     */
    public static final class Definitions {
        final byte[] table;

        public Definitions(Map<String, ? extends ObservationType> types, Map<SatelliteSystem, ? extends TimeScale> scales, Map<String, ? extends TimeSystem> systems, TimeScales known) {
            StringBuilder s = new StringBuilder();
            types.forEach((name, type) -> {
                String code = type.getSignalCode() == SignalCode.CODELESS ? "" : type.getSignalCode().name();
                s.append("type\t").append(plain(name, 3)).append('\t').append(plain(type.getName(), 3)).append('\t').append(type.getMeasurementType().ordinal()).append('\t').append(code).append('\t');
                for (SatelliteSystem system : SatelliteSystem.values()) {
                    GnssSignal signal = type.getSignal(system);
                    if (signal == null) continue;
                    // some of the format have shorter names, which they share with others
                    String own = signal instanceof PredefinedGnssSignal p ? p.name() : signal.getName();
                    if (signal.getFrequency() != signal.getRatio() * GnssSignal.F0 || own.length() != 3) throw new IllegalArgumentException("signal " + signal.getName());
                    s.append(system.getKey()).append(' ').append(plain(own, 3)).append(' ').append(Long.toHexString(Double.doubleToRawLongBits(signal.getRatio()))).append(',');
                }
                s.append('\n');
            });
            scales.forEach((system, scale) -> s.append("scale\t").append(system.getKey()).append('\t').append(plain(scale.getName(), 99)).append('\t').append(scale(scale)).append('\n'));
            systems.forEach((name, system) -> s.append("system\t").append(plain(name, 99)).append('\t').append(plain(system.getKey(), 99)).append('\t').append(scale(system.getTimeScale(known))).append('\n'));
            table = s.toString().getBytes(StandardCharsets.UTF_8);
        }

        private static String plain(String name, int most) {
            if (name.length() > most || name.chars().anyMatch(c -> c < ' ' || c > '~')) throw new IllegalArgumentException("name " + name);
            return name;
        }

        private static String scale(TimeScale scale) {
            if (scale instanceof ConstantOffsetTimeScale) { TimeOffset o = scale.offsetFromTAI(AbsoluteDate.J2000_EPOCH); return o.getSeconds() + "\t" + o.getAttoSeconds(); }
            if (scale instanceof UTCScale) return "utc";
            if (scale instanceof GLONASSScale) return "glonass";
            throw new IllegalArgumentException("time scale " + scale.getName());
        }
    }

    private static MemorySegment table(Definitions own, Arena arena) { return own == null ? MemorySegment.NULL : arena.allocateFrom(JAVA_BYTE, own.table.length == 0 ? new byte[1] : own.table); }
    private static long length(Definitions own) { return own == null ? 0 : own.table.length; }

    private final Arena arena = Arena.ofShared();
    final MemorySegment handle;

    /** Of {@code STATIONS} and {@code BIASES} there may be several files, with a zero byte between them. */
    public RustGnssFiles(RustContext context, Kind kind, byte[] file) throws IOException { this(context, kind, file, null); }

    /** Reads a file of observations or clocks with types and time scales of the program; {@code own} may be null. */
    public RustGnssFiles(RustContext context, Kind kind, byte[] file, Definitions own) throws IOException { this(context, kind, file, own, null); }

    /** Reads a file as {@code how} says, which gets the problems; strictly if it is null. */
    public RustGnssFiles(RustContext context, Kind kind, byte[] file, Definitions own, RustReading how) throws IOException {
        String reason = null;
        try (Arena local = Arena.ofConfined()) {
            MemorySegment text = local.allocate(400);
            handle = (MemorySegment) READ.invokeExact(context.handle, kind.ordinal(), local.allocateFrom(JAVA_BYTE, file), (long) file.length, table(own, local), length(own), text, text.byteSize(), RustReading.handle(how));
            if (handle.address() == 0) reason = text.getString(0, StandardCharsets.UTF_8);
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (reason != null) { arena.close(); throw new IOException(reason); }
    }

    private RustGnssFiles(MemorySegment handle) { this.handle = handle; }

    /**
     * Clock files joined into one, as by {@code RinexClock.splice}: of files that start at the same date only the first is used, and where files overlap, a line is left out.
     * @throws IOException if there is a longer gap, or no file
     */
    public static RustGnssFiles splice(List<RustGnssFiles> files, double maxGap) throws IOException {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment all = local.allocate(ADDRESS, Math.max(1, files.size())), text = local.allocate(400);
            for (int i = 0; i < files.size(); i++) all.setAtIndex(ADDRESS, i, files.get(i).handle);
            MemorySegment made = (MemorySegment) SPLICE.invokeExact(all, (long) files.size(), maxGap, text, text.byteSize());
            if (made.address() == 0) throw new IOException(text.getString(0, StandardCharsets.UTF_8));
            return new RustGnssFiles(made);
        } catch (IOException | RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Earth orientation of a SINEX file with stations, as from {@code Sinex.getEopLoader}, with the leap seconds of {@code leaps}.
     * @throws IOException if there is none, or if the pole, the length of day or UT1-UTC is missing, for which Orekit takes 0
     */
    public RustContext earthOrientation(RustContext leaps, IERSConventions c, boolean tides, ITRFVersion itrf) throws IOException { return earthOrientation(leaps, c, tides, itrf, null); }

    /** The same as {@code how} says, or strictly if it is null. */
    public RustContext earthOrientation(RustContext leaps, IERSConventions c, boolean tides, ITRFVersion itrf, RustReading how) throws IOException {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment message = local.allocate(400), length = local.allocate(JAVA_LONG);
            MemorySegment made = (MemorySegment) EOP.invokeExact(leaps.handle, handle, Integer.parseInt(c.name().substring(5)), tides ? 1 : 0, itrf.getYear(), message, message.byteSize(), length, RustReading.handle(how));
            if (made.address() == 0) throw new IOException(new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8));
            return new RustContext(made);
        } catch (IOException | RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Frees the file; tables taken from it cannot be used any more. */
    @Override public void close() {
        if (!arena.scope().isAlive()) return;
        arena.close();
        try { FREE.invokeExact(handle); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** A table in place, without a copy. */
    public MemorySegment table(Enum<?> table) {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment size = local.allocate(JAVA_LONG);
            MemorySegment start = (MemorySegment) TABLE.invokeExact(handle, table.ordinal(), size);
            return start.reinterpret(size.get(JAVA_LONG, 0), arena, null).asReadOnly();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Everything that is not in tables, such as the header: the name of each item and its fields. Numbers can be read with
     * {@link Double#parseDouble}; dates take two fields, seconds and attoseconds since 2000-01-01T12:00:00 TAI.
     */
    public List<List<String>> records() {
        try (Arena local = Arena.ofConfined()) {
            long n = (long) DESCRIBE.invokeExact(handle, MemorySegment.NULL, 0L);
            MemorySegment text = local.allocate(n);
            n = (long) DESCRIBE.invokeExact(handle, text, n);
            return new String(text.toArray(JAVA_BYTE), StandardCharsets.UTF_8).lines().map(line -> Arrays.stream(line.split("\t", -1)).map(RustGnssFiles::unescape).toList()).toList();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Bias, rate and acceleration of a clock at some dates, as {@code RinexClock.extractClockModel(name, samples).getOffset(date)}; NaN where there
     * are no values. Clocks are counted in the order of the {@code clock} records.
     */
    public double[] clockOffsets(int clock, int samples, List<AbsoluteDate> dates) {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment at = local.allocate(JAVA_LONG, 2L * dates.size()), out = local.allocate(JAVA_DOUBLE, 3L * dates.size());
            for (int i = 0; i < dates.size(); i++) {
                at.setAtIndex(JAVA_LONG, 2L * i, dates.get(i).getSeconds());
                at.setAtIndex(JAVA_LONG, 2L * i + 1, dates.get(i).getAttoSeconds());
            }
            if ((int) OFFSETS.invokeExact(handle, (long) clock, (long) samples, at, (long) dates.size(), out) != 0) throw new IllegalArgumentException("not a file with clocks");
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static final MethodHandle RECEIVER = Native.bind("orekit_rs_receiver_clock", FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle TOGETHER = Native.bind("orekit_rs_observed_together", FunctionDescriptor.of(JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));

    /** The offset, rate and acceleration of the clock of the receiver at each date, as {@code RinexObservation.extractClockModel}: NaN outside of the observations, null if there is no such model. */
    public double[] receiverClock(int points, List<AbsoluteDate> dates) {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment out = local.allocate(JAVA_DOUBLE, 3L * dates.size());
            return switch ((int) RECEIVER.invokeExact(handle, (long) points, (long) dates.size(), RustTles.epochs(local, dates), out)) {
                case 0 -> out.toArray(JAVA_DOUBLE);
                case 1 -> null;
                default -> throw new IllegalArgumentException("not a file with observations");
            };
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The end of the rows of satellites that were observed together, as {@code RinexObservation.bundleByDates}. */
    public long[] together() {
        try (Arena local = Arena.ofConfined()) {
            int n = (int) (long) TOGETHER.invokeExact(handle, MemorySegment.NULL, 0L);
            MemorySegment out = local.allocate(JAVA_LONG, n);
            long all = (long) TOGETHER.invokeExact(handle, out, (long) n);
            return out.toArray(JAVA_LONG);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Phase center variations in some directions, for a pattern in the order of the {@code pattern} records; NaN where there is none. */
    public double[] variations(int pattern, List<Vector3D> directions) {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment in = local.allocate(JAVA_DOUBLE, 3L * directions.size()), out = local.allocate(JAVA_DOUBLE, directions.size());
            long at = 0;
            for (Vector3D d : directions) for (double x : new double[] {d.getX(), d.getY(), d.getZ()}) in.setAtIndex(JAVA_DOUBLE, at++, x);
            if ((int) VARIATIONS.invokeExact(handle, (long) pattern, in, (long) directions.size(), out) != 0) throw new IllegalArgumentException("no such pattern");
            return out.toArray(JAVA_DOUBLE);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Combinations of the observations in some rows, 24 bytes each: value and combined frequency (doubles), row (int), and the places in the row
     * of the two or four observations used (bytes, -1 for none).
     */
    public MemorySegment combine(Combination kind, long firstRow, long rows, SegmentAllocator allocator) {
        try {
            long n = (long) COMBINE.invokeExact(handle, kind.ordinal(), firstRow, rows, MemorySegment.NULL, 0L);
            if (n < 0) throw new IllegalArgumentException("not a file with observations");
            MemorySegment out = allocator.allocate(24 * n, 8);
            n = (long) COMBINE.invokeExact(handle, kind.ordinal(), firstRow, rows, out, n);
            return out;
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Index among the {@code satellite} and {@code receiver} records of the antenna that a satellite has at a date, -1 if there is none. */
    public int findAntenna(SatInSystem satellite, AbsoluteDate date) {
        try { return (int) FIND.invokeExact(handle, (byte) satellite.getSystem().getKey(), satellite.getPRN(), date.getSeconds(), date.getAttoSeconds()); }
        catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Index among the {@code eccentricity} records of a station of the one for a date, -1 if there is none. */
    public int findEccentricity(int station, AbsoluteDate date) { return find(0, station, date); }

    /** Index among the {@code antenna} records of a station of the one for a date, -1 if there is none. */
    public int findStationAntenna(int station, AbsoluteDate date) { return find(1, station, date); }

    /** Index among the {@code bias} records of a series of the one for a date, -1 if there is none. */
    public int findBias(int series, AbsoluteDate date) { return find(0, series, date); }

    /** From this date on, Orekit gives the entry with this index, or none if it is -1. */
    public record Change(AbsoluteDate date, int entry) { }

    /** What Orekit gives at which dates, which can be other {@code eccentricity} records than those of {@link #findEccentricity}. */
    public List<Change> orekitEccentricities(int station) { return changes(0, station); }

    /** The same for the {@code antenna} records of {@link #findStationAntenna}. */
    public List<Change> orekitStationAntennas(int station) { return changes(1, station); }

    /** The same for the {@code bias} records of {@link #findBias}. */
    public List<Change> orekitBiases(int series) { return changes(0, series); }

    /** Negative attoseconds stand for a date that is no finite number. */
    static AbsoluteDate date(long seconds, long attos) {
        if (attos >= 0) return new AbsoluteDate(new TimeOffset(seconds, attos));
        return seconds == 0 ? new AbsoluteDate(TimeOffset.NaN) : seconds < 0 ? AbsoluteDate.PAST_INFINITY : AbsoluteDate.FUTURE_INFINITY;
    }

    private List<Change> changes(int table, int item) {
        for (long room = 100; ; ) {
            try (Arena local = Arena.ofConfined()) {
                MemorySegment out = local.allocate(24 * room, 8);
                long n = (long) CHANGES.invokeExact(handle, table, (long) item, out, room);
                if (n > room) { room = n; continue; }
                List<Change> all = new ArrayList<>();
                for (long i = 0; i < n; i++) all.add(new Change(date(out.getAtIndex(JAVA_LONG, 3 * i), out.getAtIndex(JAVA_LONG, 3 * i + 1)), (int) out.getAtIndex(JAVA_LONG, 3 * i + 2)));
                return all;
            } catch (Throwable t) { throw new IllegalStateException(t); }
        }
    }

    private int find(int table, int item, AbsoluteDate date) {
        try { return (int) SINEX_FIND.invokeExact(handle, table, (long) item, date.getSeconds(), date.getAttoSeconds()); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Sets the format version in which {@link #write} writes a RINEX file. */
    public void setVersion(double version) {
        try { SET_VERSION.invokeExact(handle, version); } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Sets the receiver that is named in a navigation file of version 4. */
    public void setReceiver(String number, String type, String version) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] text = String.join("\t", number, type, version).getBytes(StandardCharsets.UTF_8);
            SET_RECEIVER.invokeExact(handle, arena.allocateFrom(JAVA_BYTE, text), (long) text.length);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Writes a RINEX file, as {@code RinexObservationWriter}, {@code RinexClockWriter} and {@code RinexNavigationWriter}, with the systems in the order of the file.
     * The clock of the receiver, for observations, is a polynomial of the time since a date, as in {@code PolynomialClockModel}; without
     * coefficients there is none.
     */
    public byte[] write(RustContext context, AbsoluteDate reference, double... clock) throws IOException { return write(context, null, reference, clock); }

    /** The same with the time scales that a program defines for observations of the systems; {@code own} may be null. */
    public byte[] write(RustContext context, Definitions own, AbsoluteDate reference, double... clock) throws IOException {
        try (Arena local = Arena.ofConfined()) {
            MemorySegment date = reference == null ? local.allocate(16, 8) : local.allocateFrom(JAVA_LONG, reference.getSeconds(), reference.getAttoSeconds());
            MemorySegment terms = local.allocateFrom(JAVA_DOUBLE, clock), length = local.allocate(JAVA_LONG), reason = local.allocate(400), text;
            try { text = (MemorySegment) WRITE.invokeExact(context.handle, handle, date, terms, (long) clock.length, table(own, local), length(own), length, reason, reason.byteSize()); }
            catch (Throwable t) { throw new IllegalStateException(t); }
            return take(text, length, reason);
        }
    }

    /** Copies a text written in Rust and frees it. */
    static byte[] take(MemorySegment text, MemorySegment length, MemorySegment reason) throws IOException {
        if (text.address() == 0) throw new IOException(reason.getString(0, StandardCharsets.UTF_8));
        long n = length.get(JAVA_LONG, 0);
        byte[] copy = text.reinterpret(n).toArray(JAVA_BYTE);
        try { FREE_TEXT.invokeExact(text, n); } catch (Throwable t) { throw new IllegalStateException(t); }
        return copy;
    }

    private static String unescape(String s) {
        if (s.indexOf('\\') < 0) return s;
        StringBuilder out = new StringBuilder();
        for (int i = 0; i < s.length(); i++) out.append(s.charAt(i) != '\\' ? s.charAt(i) : switch (s.charAt(++i)) { case 't' -> '\t'; case 'n' -> '\n'; default -> s.charAt(i); });
        return out.toString();
    }

    /** The plain text of a Hatanaka compressed observation file. */
    public static byte[] uncompress(byte[] file) throws IOException { return uncompress(file, null); }

    /** The same, read as {@code how} says, or strictly if it is null. */
    public static byte[] uncompress(byte[] file, RustReading how) throws IOException {
        for (long room = Math.max(400, 8L * file.length); ; ) {
            try (Arena local = Arena.ofConfined()) {
                MemorySegment out = local.allocate(room);
                long n;
                try { n = (long) HATANAKA.invokeExact(local.allocateFrom(JAVA_BYTE, file), (long) file.length, out, room, RustReading.handle(how)); } catch (Throwable t) { throw new IllegalStateException(t); }
                if (n < 0) throw new IOException(out.getString(0, StandardCharsets.UTF_8));
                if (n <= room) return out.asSlice(0, n).toArray(JAVA_BYTE);
                room = n;
            }
        }
    }
}
