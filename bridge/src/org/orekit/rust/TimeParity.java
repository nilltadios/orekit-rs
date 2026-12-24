package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import org.orekit.data.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares scale offsets and both calendar conversions with Java Orekit, to the attosecond. */
public final class TimeParity {
    private static final FunctionDescriptor CONVERT = FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS);
    private static final MethodHandle to = Native.bind("orekit_rs_to_calendar", CONVERT), from = Native.bind("orekit_rs_from_calendar", CONVERT);

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 300_000;
        Path data = Setup.orekitData();
        TimeScales ts = DataContext.getDefault().getTimeScales();
        TimeScale[] scales = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC()};
        List<UTCTAIOffset> leaps = ts.getUTC().getUTCTAIOffsets();
        long failures = 0;
        try (RustContext ctx = new RustContext(data)) {
            for (int k = 0; k < scales.length; k++) {
                SplittableRandom r = new SplittableRandom(k);
                List<AbsoluteDate> dates = new ArrayList<>(n);
                for (int i = 0; i < n; i++) {
                    TimeOffset frac = new TimeOffset(0L, r.nextLong(1_000_000_000_000_000_000L));
                    dates.add(switch (i % 6) {
                        case 0 -> new AbsoluteDate(new TimeOffset(r.nextLong(-1_300_000_000L, 1_000_000_000L), 0L).add(frac)); // 1958-2031
                        case 1 -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy(r.nextDouble() * 6 - 3);              // near leaps
                        case 2 -> new AbsoluteDate(new TimeOffset(r.nextLong(-200_000_000_000L, 200_000_000_000L), 0L).add(frac)); // years -4300..8300
                        case 3 -> edge(r, scales[k]);
                        case 4 -> {
                            // from the start of a leap to its end, by attoseconds next to both
                            UTCTAIOffset leap = leaps.get(r.nextInt(leaps.size()));
                            AbsoluteDate end = r.nextBoolean() ? leap.getDate() : leap.getValidityStart();
                            yield r.nextBoolean() ? end.shiftedBy(new TimeOffset(0L, r.nextLong(-2, 3))) : leap.getDate().shiftedBy(leap.getLeap().toDouble() * 1.1 * r.nextDouble());
                        }
                        default -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy((double) r.nextInt(-62, 3));           // whole seconds
                    });
                }
                failures += compare(ctx, k, scales[k].getName(), scales[k], dates);
            }
        } catch (java.io.IOException | IllegalArgumentException | IllegalStateException e) {
            // the calendar is needed to read the leap seconds
            System.out.println("FAIL " + e);
            failures++;
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL TO THE ATTOSECOND" : failures + " DATES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** The start of a day around which the calendar is special, or attoseconds or some time from there. */
    static AbsoluteDate edge(SplittableRandom r, TimeScale scale) {
        int year = switch (r.nextInt(5)) { case 0 -> r.nextInt(-1, 3); case 1 -> 1582; case 2 -> 100 * r.nextInt(-46, 84); case 3 -> 400 * r.nextInt(-11, 21); default -> r.nextInt(-4600, 8300); };
        DateComponents day = year == 1582 ? new DateComponents(1582, 10, r.nextBoolean() ? r.nextInt(1, 5) : r.nextInt(15, 32))
            : new DateComponents(new DateComponents(year, r.nextInt(1, 13), 1), r.nextInt(-2, 2));
        TimeOffset after = switch (r.nextInt(4)) {
            case 0 -> new TimeOffset(0L, r.nextLong(-2, 3));
            case 1 -> new TimeOffset(r.nextLong(-2, 86400), 500_000_000_000_000_000L);
            case 2 -> new TimeOffset(43200L, r.nextLong(-2, 3));
            default -> new TimeOffset(r.nextLong(86400), r.nextLong(1_000_000_000_000_000_000L));
        };
        return new AbsoluteDate(day, scale).shiftedBy(after);
    }

    /** Compares one scale at the given dates; returns the number of differences. */
    static long compare(RustContext ctx, int id, String name, TimeScale scale, List<AbsoluteDate> dates) throws Throwable {
        int n = dates.size();
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = RustTles.epochs(arena, dates), out = arena.allocate(JAVA_LONG, 9L * n);
            MemorySegment cal = arena.allocate(JAVA_LONG, 7L * n), back = arena.allocate(JAVA_LONG, 2L * n);
            if ((int) to.invokeExact(ctx.handle, id, (long) n, in, out) != 0) throw new IllegalStateException();
            long badOffset = 0, badCalendar = 0, badBack = 0;
            String first = "";
            for (int i = 0; i < n; i++) {
                TimeOffset o = scale.offsetFromTAI(dates.get(i));
                DateTimeComponents c = dates.get(i).getComponents(scale);
                long[] want = {o.getSeconds(), o.getAttoSeconds(), c.getDate().getYear(), c.getDate().getMonth(), c.getDate().getDay(),
                    c.getTime().getHour(), c.getTime().getMinute(), c.getTime().getSplitSecond().getSeconds(), c.getTime().getSplitSecond().getAttoSeconds()};
                long[] got = out.asSlice(72L * i, 72).toArray(JAVA_LONG);
                if (want[0] != got[0] || want[1] != got[1]) badOffset++;
                if (!Arrays.equals(want, 2, 9, got, 2, 9)) badCalendar++;
                if (first.isEmpty() && !Arrays.equals(want, got)) first = " first: " + dates.get(i).getSeconds() + "s java=" + Arrays.toString(want) + " rust=" + Arrays.toString(got);
                for (int j = 0; j < 7; j++) cal.setAtIndex(JAVA_LONG, 7L * i + j, want[j + 2]);
            }
            boolean refused = (int) from.invokeExact(ctx.handle, id, (long) n, cal, back) != 0;
            if (refused) { badBack++; first += " a calendar date is refused"; }
            for (int i = 0; i < n && !refused; i++) {
                AbsoluteDate want = new AbsoluteDate(dates.get(i).getComponents(scale), scale);
                if (want.getSeconds() != back.getAtIndex(JAVA_LONG, 2L * i) || want.getAttoSeconds() != back.getAtIndex(JAVA_LONG, 2L * i + 1)) {
                    if (badBack++ == 0 && first.isEmpty()) first = " first back: " + want.getSeconds() + "," + want.getAttoSeconds() + " rust=" + back.getAtIndex(JAVA_LONG, 2L * i) + "," + back.getAtIndex(JAVA_LONG, 2L * i + 1);
                }
            }
            long bad = badOffset + badCalendar + badBack;
            System.out.printf("%-4s %-6s %,d dates: %d offsets, %d calendar readings, %d conversions back differ%s%n",
                bad == 0 ? "PASS" : "FAIL", name, n, badOffset, badCalendar, badBack, first);
            return bad;
        }
    }
}
