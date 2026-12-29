package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Leap seconds, binary time codes of CCSDS and {@code .Z} files, read by Rust. */
public final class RustDates {
    private static final MethodHandle LEAPS = Native.bind("orekit_rs_leaps", FunctionDescriptor.of(ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle CODE = Native.bind("orekit_rs_time_code", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle UNCOMPRESS = Native.bind("orekit_rs_uncompress", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));

    private static final MethodHandle CALENDAR = Native.bind("orekit_rs_calendar", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));

    /** Files with the history of TAI-UTC: of the USNO, of the IERS, of AGI, and Bulletins A. */
    public enum LeapFormat { TAI_UTC, HISTORY, AGI, BULLETIN_A }

    private RustDates() { }

    /**
     * The history of TAI-UTC: a line {@code leap} with its modified Julian day, date, the date from which the new offset is valid and the leap for each change, and a line
     * {@code offset} for each of {@code dates}. Only for Bulletins A there may be several files, with a zero character after each but the last.
     * @throws IOException if the file cannot be read; other than Orekit, this does not skip lines that it does not understand
     */
    public static String leaps(LeapFormat format, byte[] file, List<AbsoluteDate> dates) throws IOException { return leaps(format, file, dates, null); }

    /** The same as {@code how} says, or strictly if it is null. */
    public static String leaps(LeapFormat format, byte[] file, List<AbsoluteDate> dates, RustReading how) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment d = arena.allocate(JAVA_LONG, 2L * dates.size());
            for (int i = 0; i < dates.size(); i++) put(d, i, dates.get(i));
            return text((MemorySegment) LEAPS.invokeExact(format.ordinal(), arena.allocateFrom(JAVA_BYTE, file), (long) file.length, (long) dates.size(), d, RustReading.handle(how)));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** Like {@link AbsoluteDate#parseCCSDSUnsegmentedTimeCode}; {@code epoch} may be null. */
    public static AbsoluteDate unsegmented(RustContext c, byte preamble1, byte preamble2, byte[] time, AbsoluteDate epoch) throws IOException { return code(c, 0, preamble1, preamble2, time, epoch); }

    /** Like {@link AbsoluteDate#parseCCSDSDaySegmentedTimeCode}; {@code epoch} may be null. */
    public static AbsoluteDate daySegmented(RustContext c, byte preamble, byte[] time, DateComponents epoch) throws IOException {
        return code(c, 1, preamble, (byte) 0, time, epoch == null ? null : new AbsoluteDate(new TimeOffset(epoch.getMJD(), 0L)));
    }

    /** Like {@link AbsoluteDate#parseCCSDSCalendarSegmentedTimeCode}. */
    public static AbsoluteDate calendarSegmented(RustContext c, byte preamble, byte[] time) throws IOException { return code(c, 2, preamble, (byte) 0, time, null); }

    /** Like {@link AbsoluteDate#AbsoluteDate(String, TimeScale)} for UTC. */
    public static AbsoluteDate iso8601(RustContext c, String date) throws IOException { return code(c, 3, (byte) 0, (byte) 0, date.getBytes(StandardCharsets.UTF_8), null); }

    /**
     * Answers questions about calendars, clocks and texts of dates, one in each line, as {@link CalendarParity} asks them: a name and its values between bars, numbers by their bits and
     * dates as seconds and attoseconds. There is a line for each answer, with nothing after the name if there is none.
     */
    public static List<String> calendar(RustContext c, List<String> questions) {
        byte[] all = String.join("\n", questions).getBytes(StandardCharsets.UTF_8);
        try (Arena arena = Arena.ofConfined()) {
            return List.of(text((MemorySegment) CALENDAR.invokeExact(c.handle, arena.allocateFrom(JAVA_BYTE, all), (long) all.length)).split("\n", -1));
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static AbsoluteDate code(RustContext c, int kind, byte preamble1, byte preamble2, byte[] time, AbsoluteDate epoch) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment e = epoch == null ? MemorySegment.NULL : arena.allocate(JAVA_LONG, 2);
            if (epoch != null) put(e, 0, epoch);
            String[] parts = text((MemorySegment) CODE.invokeExact(c.handle, kind, arena.allocateFrom(JAVA_BYTE, preamble1, preamble2), arena.allocateFrom(JAVA_BYTE, time), (long) time.length, e)).split("\\|");
            return new AbsoluteDate(new TimeOffset(Long.parseLong(parts[1]), Long.parseLong(parts[2])));
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /** The content of a {@code .Z} file. */
    public static byte[] uncompress(byte[] file) throws IOException {
        for (long room = Math.max(400, 8L * file.length); ; ) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment out = arena.allocate(room);
                long n;
                try { n = (long) UNCOMPRESS.invokeExact(arena.allocateFrom(JAVA_BYTE, file), (long) file.length, out, room); } catch (Throwable t) { throw new IllegalStateException(t); }
                if (n < 0) throw new IOException(out.getString(0, StandardCharsets.UTF_8));
                if (n <= room) return out.asSlice(0, n).toArray(JAVA_BYTE);
                room = n;
            }
        }
    }

    private static void put(MemorySegment dates, int i, AbsoluteDate d) {
        dates.setAtIndex(JAVA_LONG, 2L * i, d.getSeconds());
        dates.setAtIndex(JAVA_LONG, 2L * i + 1, d.getAttoSeconds());
    }

    private static String text(MemorySegment made) throws IOException { return new String(RustCcsds.take(made), StandardCharsets.UTF_8); }
}
