package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Ephemerides made of known states, as {@code OrekitEphemerisFile} and {@code OrekitAttitudeEphemerisFile}, and what can be made of SP3 files: the same in another frame, their clocks and their headers. */
public final class RustMadeFiles {
    private static final MethodHandle MADE = Native.bind("orekit_rs_ephemeris_made", FunctionDescriptor.of(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle DATES = Native.bind("orekit_rs_ephemeris_made_dates", FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_attitudes_made", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    private RustMadeFiles() { }

    /**
     * States of a satellite, which starts anew if {@code anew}.
     * @param conditions 1, 2 or 3 if attitudes are interpolated by their rotations alone, also by their rates, or also by their accelerations
     * @param frame 0 GCRF, 1 EME2000, 2 TEME, 3 ITRF; not used for attitudes
     */
    public record Segment(int satellite, boolean anew, int samples, int conditions, int frame) { }

    private static MemorySegment segments(Arena arena, List<Segment> all, List<Integer> counts) {
        int[] v = new int[6 * all.size() + 1];
        for (int i = 0; i < all.size(); i++) {
            Segment s = all.get(i);
            System.arraycopy(new int[] {s.satellite, s.anew ? 1 : 0, s.samples, s.conditions, counts.get(i), s.frame}, 0, v, 6 * i, 6);
        }
        return arena.allocateFrom(JAVA_INT, v);
    }

    /** An ephemeris whose satellites are called "satellite 0" and so on. */
    public static RustEphemerisFile orbits(RustContext context, List<Segment> segments, List<List<TimeStampedPVCoordinates>> points) throws IOException {
        try (Arena arena = Arena.ofConfined()) {
            List<TimeStampedPVCoordinates> all = points.stream().flatMap(List::stream).toList();
            MemorySegment p = arena.allocate(88L * all.size() + 8, 8), message = arena.allocate(400), length = arena.allocate(JAVA_LONG);
            for (int i = 0; i < all.size(); i++) {
                TimeStampedPVCoordinates pv = all.get(i);
                put(p, 11L * i, pv.getDate());
                MemorySegment.copy(pv.getPosition().toArray(), 0, p, JAVA_DOUBLE, 88L * i + 16, 3);
                MemorySegment.copy(pv.getVelocity().toArray(), 0, p, JAVA_DOUBLE, 88L * i + 40, 3);
                MemorySegment.copy(pv.getAcceleration().toArray(), 0, p, JAVA_DOUBLE, 88L * i + 64, 3);
            }
            MemorySegment handle = (MemorySegment) MADE.invokeExact((long) segments.size(), segments(arena, segments, points.stream().map(List::size).toList()), p, message, 400L, length);
            if (handle.address() == 0) throw new IOException(new String(message.asSlice(0, length.get(JAVA_LONG, 0)).toArray(JAVA_BYTE), StandardCharsets.UTF_8));
            return new RustEphemerisFile(context, handle, null);
        } catch (IOException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static void put(MemorySegment s, long at, AbsoluteDate date) { s.setAtIndex(JAVA_LONG, at, date.getSeconds()); s.setAtIndex(JAVA_LONG, at + 1, date.getAttoSeconds()); }

    /** Seconds and attoseconds of the first and the last date of a satellite. */
    public static long[] dates(RustEphemerisFile file, int satellite) {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment out = arena.allocate(32, 8);
            DATES.invokeExact(file.handle(), (long) satellite, out);
            return out.toArray(JAVA_LONG);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    /**
     * Attitudes of a satellite, 10 numbers for each date, not numbers where there are none; null if the file cannot be made.
     * @param span gets seconds and attoseconds of its first and last date
     */
    public static double[][] attitudes(List<Segment> segments, List<List<TimeStampedAngularCoordinates>> points, int satellite, List<AbsoluteDate> dates, long[] span) {
        try (Arena arena = Arena.ofConfined()) {
            List<TimeStampedAngularCoordinates> all = points.stream().flatMap(List::stream).toList();
            MemorySegment p = arena.allocate(96L * all.size() + 8, 8), out = arena.allocate(80L * dates.size() + 8, 8), ends = arena.allocate(32, 8);
            for (int i = 0; i < all.size(); i++) {
                put(p, 12L * i, all.get(i).getDate());
                MemorySegment.copy(AttitudeParity.values(all.get(i)), 0, p, JAVA_DOUBLE, 96L * i + 16, 10);
            }
            int code = (int) ATTITUDES.invokeExact((long) segments.size(), segments(arena, segments, points.stream().map(List::size).toList()), p, satellite, (long) dates.size(), RustTles.epochs(arena, dates), out, ends);
            if (code != 0) return null;
            System.arraycopy(ends.toArray(JAVA_LONG), 0, span, 0, 4);
            double[][] rows = new double[dates.size()][];
            for (int i = 0; i < rows.length; i++) rows[i] = out.asSlice(80L * i, 80).toArray(JAVA_DOUBLE);
            return rows;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
