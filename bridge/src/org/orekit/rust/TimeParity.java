package org.orekit.rust;

import java.io.File;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import org.orekit.data.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares scale offsets and both calendar conversions with Java Orekit, to the attosecond. */
public final class TimeParity {
    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 300_000;
        Path data = Path.of(System.getProperty("orekit.data"));
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(data.toString())));
        TimeScales ts = DataContext.getDefault().getTimeScales();
        TimeScale[] scales = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC()};
        FunctionDescriptor d = FunctionDescriptor.of(JAVA_INT, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS);
        MethodHandle to = Native.bind("orekit_rs_to_calendar", d), from = Native.bind("orekit_rs_from_calendar", d);
        long failures = 0;
        try (Arena arena = Arena.ofConfined(); RustContext ctx = new RustContext(data)) {
            MemorySegment in = arena.allocate(JAVA_LONG, 2L * n), out = arena.allocate(JAVA_LONG, 9L * n);
            MemorySegment cal = arena.allocate(JAVA_LONG, 7L * n), back = arena.allocate(JAVA_LONG, 2L * n);
            List<UTCTAIOffset> leaps = ts.getUTC().getUTCTAIOffsets();
            for (int k = 0; k < scales.length; k++) {
                SplittableRandom r = new SplittableRandom(k);
                AbsoluteDate[] dates = new AbsoluteDate[n];
                for (int i = 0; i < n; i++) {
                    TimeOffset frac = new TimeOffset(0L, r.nextLong(1_000_000_000_000_000_000L));
                    dates[i] = switch (i % 4) {
                        case 0 -> new AbsoluteDate(new TimeOffset(r.nextLong(-1_300_000_000L, 1_000_000_000L), 0L).add(frac)); // 1958-2031
                        case 1 -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy(r.nextDouble() * 6 - 3);              // near leaps
                        case 2 -> new AbsoluteDate(new TimeOffset(r.nextLong(-200_000_000_000L, 200_000_000_000L), 0L).add(frac)); // years -4300..8300
                        default -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy((double) r.nextInt(-62, 3));           // whole seconds
                    };
                    in.setAtIndex(JAVA_LONG, 2L * i, dates[i].getSeconds());
                    in.setAtIndex(JAVA_LONG, 2L * i + 1, dates[i].getAttoSeconds());
                }
                if ((int) to.invokeExact(ctx.handle, k, (long) n, in, out) != 0) throw new IllegalStateException();
                long badOffset = 0, badCalendar = 0, badBack = 0;
                String first = "";
                for (int i = 0; i < n; i++) {
                    TimeOffset o = scales[k].offsetFromTAI(dates[i]);
                    DateTimeComponents c = dates[i].getComponents(scales[k]);
                    long[] want = {o.getSeconds(), o.getAttoSeconds(), c.getDate().getYear(), c.getDate().getMonth(), c.getDate().getDay(),
                        c.getTime().getHour(), c.getTime().getMinute(), c.getTime().getSplitSecond().getSeconds(), c.getTime().getSplitSecond().getAttoSeconds()};
                    long[] got = out.asSlice(72L * i, 72).toArray(JAVA_LONG);
                    if (want[0] != got[0] || want[1] != got[1]) badOffset++;
                    if (!Arrays.equals(want, 2, 9, got, 2, 9)) badCalendar++;
                    if (first.isEmpty() && !Arrays.equals(want, got)) first = " first: " + dates[i].getSeconds() + "s java=" + Arrays.toString(want) + " rust=" + Arrays.toString(got);
                    for (int j = 0; j < 7; j++) cal.setAtIndex(JAVA_LONG, 7L * i + j, want[j + 2]);
                }
                if ((int) from.invokeExact(ctx.handle, k, (long) n, cal, back) != 0) throw new IllegalStateException("calendar date rejected");
                for (int i = 0; i < n; i++) {
                    AbsoluteDate want = new AbsoluteDate(dates[i].getComponents(scales[k]), scales[k]);
                    if (want.getSeconds() != back.getAtIndex(JAVA_LONG, 2L * i) || want.getAttoSeconds() != back.getAtIndex(JAVA_LONG, 2L * i + 1)) {
                        if (badBack++ == 0 && first.isEmpty()) first = " first back: " + want.getSeconds() + "," + want.getAttoSeconds() + " rust=" + back.getAtIndex(JAVA_LONG, 2L * i) + "," + back.getAtIndex(JAVA_LONG, 2L * i + 1);
                    }
                }
                long bad = badOffset + badCalendar + badBack;
                failures += bad;
                System.out.printf("%-4s %-6s %,d dates: %d offsets, %d calendar readings, %d conversions back differ%s%n",
                    bad == 0 ? "PASS" : "FAIL", scales[k].getName(), n, badOffset, badCalendar, badBack, first);
            }
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL TO THE ATTOSECOND" : failures + " DIFFERENCES");
        System.exit(failures == 0 ? 0 : 1);
    }
}
