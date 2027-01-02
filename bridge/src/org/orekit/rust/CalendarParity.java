package org.orekit.rust;

import java.time.Instant;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.function.Supplier;
import java.util.stream.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.SexagesimalAngle;
import org.orekit.data.DataContext;
import org.orekit.time.*;

/**
 * Compares calendars, texts of dates, the dates of Java, intervals of time and angles in degrees, minutes and seconds with Orekit: what it prints and what it refuses.
 * Argument: how many cases of each kind.
 */
public final class CalendarParity {
    static TimeScales SCALES;
    static TimeScale[] CLOCKS;
    static final List<String> questions = new ArrayList<>(), answers = new ArrayList<>();
    static SplittableRandom r;

    static String show(Object o) {
        return switch (o) {
            case Double x -> x.isNaN() ? "NaN" : Long.toHexString(Double.doubleToLongBits(x));
            // dates are durations
            case TimeOffset t -> t.getSeconds() + "|" + t.getAttoSeconds();
            case DateTimeComponents t -> t.getDate().getJ2000Day() + "|" + t.getTime().getHour() + "|" + t.getTime().getMinute() + "|" + show(t.getTime().getSplitSecond());
            default -> o.toString();
        };
    }
    static String line(String name, Object... values) { return Stream.concat(Stream.of(name), Arrays.stream(values).map(CalendarParity::show)).collect(Collectors.joining("|")); }

    /** A question with Orekit's answer, which is empty where it refuses. */
    static void ask(String name, Supplier<Object[]> orekit, Object... question) {
        questions.add(line(name, question));
        String answer;
        try { answer = line(name, orekit.get()); } catch (RuntimeException e) { answer = name; }
        answers.add(answer);
    }
    static Object[] all(Object... values) { return values; }

    static int below(int n) { return r.nextInt(n); }
    static int day() { return switch (below(5)) { case 0 -> -152384 + below(9) - 4; case 1 -> -730122 + below(9) - 4; case 2 -> r.nextInt(-2_000_000, 3_000_000); default -> r.nextInt(-40_000, 30_000); }; }
    static TimeOffset time(int seconds) {
        long attos = switch (below(5)) { case 0 -> 0; case 1 -> below(1000) * 1_000_000_000_000_000L; case 2 -> 999_999_999_999_999_999L - (long) Math.pow(10, r.nextDouble(0, 17.5));
            case 3 -> (long) Math.pow(10, r.nextDouble(0, 18)); default -> r.nextLong(1_000_000_000_000_000_000L); };
        return new TimeOffset(below(3) == 0 ? seconds - 1 - below(2) : below(seconds), attos);
    }
    static DateTimeComponents reading(int zone) {
        return new DateTimeComponents(new DateComponents(day()), new TimeComponents(below(3) == 0 ? 23 * below(2) : below(24), below(3) == 0 ? 59 * below(2) : below(60), below(4) == 0 ? new TimeOffset(0L, 0L) : time(61), zone));
    }
    static int zone() { return below(3) == 0 ? 0 : 15 * r.nextInt(-56, 57) + (below(8) == 0 ? below(60) : 0); }

    static AbsoluteDate date() {
        List<UTCTAIOffset> leaps = SCALES.getUTC().getUTCTAIOffsets();
        AbsoluteDate leap = leaps.get(below(leaps.size())).getDate();
        return switch (below(12)) {
            case 0 -> AbsoluteDate.PAST_INFINITY;
            case 1 -> AbsoluteDate.FUTURE_INFINITY;
            case 2 -> new AbsoluteDate(TimeOffset.NaN);
            case 3, 4, 5 -> leap.shiftedBy(time(3)).shiftedBy(-1.0 - below(60));
            default -> new AbsoluteDate(new DateTimeComponents(new DateComponents(day()), new TimeComponents(time(86400))), CLOCKS[below(CLOCKS.length)]);
        };
    }

    static void days(int n) {
        for (int i = 0; i < n; i++) {
            int d = day();
            ask("day", () -> {
                DateComponents c = new DateComponents(d);
                return all(c.getYear(), c.getMonth(), c.getDay(), c.getJ2000Day(), c.getMJD(), c.getDayOfWeek(), c, orNone(c::getDayOfYear), orNone(c::getCalendarWeek));
            }, d);
            int year = below(3) == 0 ? new int[] {-1, 0, 1, 4, 1582, 1900, 2000, 2004}[below(8)] : r.nextInt(-5000, 5000), month = below(15) - 1, date = below(34) - 1, week = below(56) - 1, number = below(3) == 0 ? 365 + below(3) : below(368) - 1;
            ask("calendar", () -> all(new DateComponents(year, month, date).getJ2000Day()), year, month, date);
            ask("week", () -> all(DateComponents.createFromWeekComponents(year, week, date / 4).getJ2000Day()), year, week, date / 4);
            ask("day of year", () -> all(new DateComponents(year, number).getJ2000Day()), year, number);
        }
    }

    static Object orNone(Supplier<Object> value) { try { return value.get(); } catch (RuntimeException e) { return "none"; } }

    /** Days at both ends of what 32 bits can count, and their years. */
    static void lastDays(int n) {
        for (int i = 0; i < n; i++) {
            int d = below(2) == 0 ? Integer.MIN_VALUE + below(900) : Integer.MAX_VALUE - below(900), year = below(2) == 0 ? -5877490 + below(4) - 1 : 5881610 + below(4) - 2, number = below(367), week = below(55), day = below(8), month = below(13);
            ask("day", () -> {
                DateComponents c = new DateComponents(d);
                return all(c.getYear(), c.getMonth(), c.getDay(), c.getJ2000Day(), c.getMJD(), c.getDayOfWeek(), c, orNone(c::getDayOfYear), orNone(c::getCalendarWeek));
            }, d);
            ask("calendar", () -> all(new DateComponents(year, month, 1 + number / 12).getJ2000Day()), year, month, 1 + number / 12);
            ask("week", () -> all(DateComponents.createFromWeekComponents(year, week, day).getJ2000Day()), year, week, day);
            ask("day of year", () -> all(new DateComponents(year, number).getJ2000Day()), year, number);
        }
    }

    static TimeOffset any() {
        return switch (below(9)) {
            case 0 -> TimeOffset.NaN;
            case 1 -> TimeOffset.POSITIVE_INFINITY;
            case 2 -> TimeOffset.NEGATIVE_INFINITY;
            case 3 -> new TimeOffset(Long.MAX_VALUE - below(2), (long) below(2));
            case 4 -> new TimeOffset(Long.MIN_VALUE + below(2), (long) below(2));
            case 5 -> TimeOffset.ZERO;
            case 6 -> new TimeOffset((long) below(3) - 1, (long) below(3) * 499_999_999_999_999_999L);
            default -> new TimeOffset(r.nextLong() >> below(64), r.nextLong(1_000_000_000_000_000_000L));
        };
    }

    /** Which of two times is the earlier one, also if they are infinite or no numbers, and times multiplied by numbers that may be too large. */
    static void offsets(int n) {
        for (int i = 0; i < n; i++) {
            TimeOffset a = any(), b = below(4) == 0 ? a : any();
            long factor = below(6) == 0 ? below(3) - 1 : r.nextLong() >>> below(2) >> below(63);
            ask("order", () -> { AbsoluteDate x = new AbsoluteDate(a), y = new AbsoluteDate(b); return all(a.compareTo(b), x.isBefore(y), x.isAfter(y), a.equals(b)); }, a, b);
            ask("product", () -> all(a.multiply(factor)), a, factor);
            // more terms than Orekit adds without a carry
            TimeOffset[] many = new TimeOffset[below(25)];
            for (int k = 0; k < many.length; k++) many[k] = below(60) == 0 ? any() : time(1 << below(20));
            ask("sum", () -> all(new TimeOffset(many)), (Object[]) many);
            TimeOffset[] t = new TimeOffset[5];
            long[] f = new long[5];
            // mostly small enough for the whole sum
            for (int k = 0; k < 5; k++) { t[k] = below(8) == 0 ? any() : time(1 << below(20)); f[k] = below(8) == 0 ? r.nextLong() >> below(64) : below(2001) - 1000; }
            ask("products", () -> all(new TimeOffset(f[0], t[0])), f[0], t[0]);
            ask("products", () -> all(new TimeOffset(f[0], t[0], f[1], t[1])), f[0], t[0], f[1], t[1]);
            ask("products", () -> all(new TimeOffset(f[0], t[0], f[1], t[1], f[2], t[2])), f[0], t[0], f[1], t[1], f[2], t[2]);
            ask("products", () -> all(new TimeOffset(f[0], t[0], f[1], t[1], f[2], t[2], f[3], t[3])), f[0], t[0], f[1], t[1], f[2], t[2], f[3], t[3]);
            ask("products", () -> all(new TimeOffset(f[0], t[0], f[1], t[1], f[2], t[2], f[3], t[3], f[4], t[4])), f[0], t[0], f[1], t[1], f[2], t[2], f[3], t[3], f[4], t[4]);
        }
    }

    static void months(int n) {
        List<String> texts = new ArrayList<>(List.of("0", "13", "-1", "+7", "007", "", " ", "Sept", "1.0", "Jänner", "99999999999"));
        for (Month m : Month.values()) texts.addAll(List.of(m.getUpperCaseName(), m.getLowerCaseName(), m.getCapitalizedName(), m.getUpperCaseAbbreviation(), m.getLowerCaseAbbreviation(), m.getCapitalizedAbbreviation(), m.getNumber() + "", " " + m + "\t"));
        for (String t : texts) ask("month", () -> { Month m = Month.parseMonth(t); return all(m.getNumber(), m.getCapitalizedName()); }, t);
    }

    static void texts(int n) {
        for (int i = 0; i < n; i++) {
            AbsoluteDate d = date();
            int k = below(CLOCKS.length), zone = zone(), decimals = below(20);
            TimeScale clock = CLOCKS[k];
            ask("date", () -> {
                int minute = clock.minuteDuration(d);
                List<Object> out = new ArrayList<>(List.of(d.toString(clock), d.toStringWithoutUtcOffset(clock, decimals), d.toStringRfc3339(clock), d.toDate(clock).getTime(), d.getJD(clock)));
                if (d.isFinite()) {
                    DateTimeComponents ahead = d.getComponents(zone, clock);
                    if (!ahead.toString(minute).equals(d.toString(zone, clock))) throw new IllegalStateException();
                    out.addAll(List.of(ahead, ahead.toString(minute), ahead.toStringRfc3339()));
                    out.set(5, ahead.toString());
                    try {
                        Instant instant = java.time.LocalDateTime.parse(d.toStringWithoutUtcOffset(clock, 9), java.time.format.DateTimeFormatter.ISO_LOCAL_DATE_TIME).toInstant(java.time.ZoneOffset.UTC);
                        if (clock == SCALES.getUTC() && !d.toInstant(SCALES).equals(instant)) throw new IllegalStateException();
                        out.addAll(List.of(instant.getEpochSecond(), instant.getNano()));
                    } catch (java.time.format.DateTimeParseException e) { }
                }
                return out.toArray();
            }, k, d, zone, decimals);
            long s = below(4) == 0 ? 86400L * r.nextInt(-20_000, 20_000) : r.nextLong(-1_000_000_000L, 3_000_000_000L), ms = below(1000), nano = below(1_000_000_000);
            ask("unix", () -> all(new AbsoluteDate(new Date(1000 * s + ms), clock)), k, new TimeOffset(s, ms * 1_000_000_000_000_000L));
            if (s >= 0) ask("unix", () -> all(new AbsoluteDate(Instant.ofEpochSecond(s, nano), clock)), k, new TimeOffset(s, nano * 1_000_000_000L));
        }
    }

    static void clocks(int n) {
        for (int i = 0; i < n; i++) {
            int a = below(CLOCKS.length), b = below(CLOCKS.length), day = 2_451_545 + day() / 3;
            AbsoluteDate d = date();
            double seconds = below(4) == 0 ? 0 : r.nextDouble(-1e5, 2e5), year = r.nextDouble(1800, 2200);
            ask("julian date", () -> all(AbsoluteDate.createJDDate(day, seconds, CLOCKS[a], CLOCKS[b])), a, b, day, seconds);
            ask("year", () -> all(SCALES.createJulianEpoch(year), SCALES.createBesselianEpoch(year)), year);
            if (d.isFinite()) ask("clocks", () -> all(d.timeScalesOffset(CLOCKS[a], CLOCKS[b])), a, b, d);
        }
    }

    static final List<org.orekit.gnss.SatelliteSystem> SYSTEMS = List.of(org.orekit.gnss.SatelliteSystem.GPS, org.orekit.gnss.SatelliteSystem.GALILEO, org.orekit.gnss.SatelliteSystem.BEIDOU, org.orekit.gnss.SatelliteSystem.NAVIC);

    static String digits(int most) { return r.ints(below(most + 1), 0, 10).mapToObj(Integer::toString).collect(Collectors.joining()); }

    /** Weeks whose numbers begin again after some years, times of a clock some seconds later, and decimal numbers that need not fit. */
    static void weeks(int n) {
        for (int i = 0; i < n; i++) {
            int system = below(4), week = below(3) == 0 ? below(5000) : below(1024), reference = r.nextInt(-8000, 20_000), clock = below(CLOCKS.length);
            double seconds = below(4) == 0 ? 86400 * below(8) : r.nextDouble(0, 700_000), later = below(4) == 0 ? 86400 * (below(9) - 4) : r.nextDouble(-1e6, 1e6);
            ask("gnss date", () -> { GNSSDate d = new GNSSDate(week, seconds, SYSTEMS.get(system), new DateComponents(reference), SCALES); return all(d.getWeekNumber(), d.getSecondsInWeek(), d.getDate()); }, system, week, seconds, reference);
            AbsoluteDate date = date();
            if (date.isFinite()) ask("apparent", () -> all(new AbsoluteDate(date, later, CLOCKS[clock])), clock, date, later);
            String text = new String[] {"", "", "-", "+"}[below(4)] + digits(below(8) == 0 ? 20 : 6) + (below(3) == 0 ? "" : "." + digits(20)) + (below(2) == 0 ? "" : "eE".charAt(below(2)) + new String[] {"", "-", "+"}[below(3)] + below(below(4) == 0 ? 60 : 20));
            String odd = below(20) == 0 ? new StringBuilder(text + "0").insert(below(text.length() + 1), "+-.e5 x".charAt(below(7))).toString() : text;
            ask("decimal", () -> all(TimeOffset.parse(odd)), odd);
            // a sign, a point or an exponent on its own is zero
            String bare = new String[] {"", "-", "+"}[below(3)] + (below(2) == 0 ? "" : ".") + (below(2) == 0 ? "" : "e" + new String[] {"", "-", "+", "5", "-40"}[below(5)]);
            ask("decimal", () -> all(TimeOffset.parse(bare)), bare);
            if (i < 8) { String none = List.of("NaN", "nan", "+∞", "-∞", "∞", "+NaN", "Infinity", "-NAN").get(i); ask("decimal", () -> all(TimeOffset.parse(none)), none); }
        }
    }

    static void readings(int n) {
        for (int i = 0; i < n; i++) {
            int za = zone(), zb = zone(), unit = below(7);
            DateTimeComponents a = reading(0), b = reading(0);
            DateTimeComponents pa = new DateTimeComponents(a.getDate(), new TimeComponents(a.getTime().getHour(), a.getTime().getMinute(), a.getTime().getSplitSecond(), za));
            DateTimeComponents pb = new DateTimeComponents(b.getDate(), new TimeComponents(b.getTime().getHour(), b.getTime().getMinute(), b.getTime().getSplitSecond(), zb));
            TimeUnit u = TimeUnit.values()[unit];
            long count = below(3) == 0 ? u.convert(r.nextInt(-3, 4), TimeUnit.DAYS) : u.convert(r.nextLong(-100_000_000L, 100_000_000L), TimeUnit.SECONDS) + below(3) - 1;
            double seconds = below(3) == 0 ? 86400.0 * r.nextInt(-3, 4) : r.nextDouble(-1e6, 1e6);
            ask("later", () -> all(new DateTimeComponents(a, count, u)), a, count, unit);
            ask("shifted", () -> all(new DateTimeComponents(a, seconds)), a, seconds);
            ask("since", () -> all(pa.offsetFrom(pb), pa.offsetFrom(pb, u)), a, za, b, zb, unit);
        }
    }

    static void others(int n) {
        for (int i = 0; i < n; i++) {
            double t = switch (below(8)) { case 0 -> 0; case 1 -> -0.0; case 2 -> 86400.0 * r.nextInt(-3, 4); case 3 -> r.nextInt(-200_000, 200_000); case 4 -> Double.NaN; case 5 -> Math.pow(10, r.nextDouble(-20, 1)); default -> r.nextDouble(-1e6, 1e6); };
            ask("duration", () -> all(TimeUtils.secondsToDHMS(t)), t);
            double angle = switch (below(4)) { case 0 -> FastMath.toRadians(r.nextInt(-720, 720) / 60.0); case 1 -> r.nextDouble(-0.02, 0.02); case 2 -> -0.0; default -> r.nextDouble(-7, 7); };
            ask("sexagesimal", () -> { SexagesimalAngle s = new SexagesimalAngle(angle); return all(s.getSign(), s.getDegree(), s.getArcMinute(), s.getArcSecond(), s.getAngle()); }, angle);
            List<AbsoluteDate> few = List.of(date(), date(), date());
            AbsoluteDate[] d = IntStream.range(0, 4).mapToObj(j -> below(2) == 0 ? few.get(below(3)) : date()).toArray(AbsoluteDate[]::new);
            ask("interval", () -> {
                TimeInterval one = TimeInterval.of(d[0], d[1]), other = TimeInterval.of(d[2], d[3]);
                return all(one.getStartDate(), one.getEndDate(), one.duration(), one.contains(d[2]), one.contains(other), one.intersects(other), TimeInterval.UNLIMITED.contains(d[0]));
            }, (Object[]) d);
        }
    }

    static void moving(int n) {
        for (int i = 0; i < n; i++) {
            AbsoluteDate at = new AbsoluteDate(new TimeOffset(r.nextLong(1_000_000_000L), 0L));
            List<TimeStampedDoubleAndDerivative> samples = new ArrayList<>();
            double t = r.nextDouble(-20, 1);
            for (int k = below(7) + 1; k > 0; k--) { samples.add(new TimeStampedDoubleAndDerivative(at.shiftedBy(t), r.nextDouble(-5, 5), r.nextDouble(-1, 1))); t += r.nextDouble(1, 8); }
            int points = below(6) + 1;
            double threshold = below(3) == 0 ? 1e-3 : r.nextDouble(0, 5);
            List<Object> question = new ArrayList<>(List.of(points, threshold, at));
            for (var s : samples) question.addAll(List.of(s.getDate(), s.getValue(), s.getDerivative()));
            ask("moving", () -> { var v = new TimeStampedDoubleAndDerivativeHermiteInterpolator(points, threshold).interpolate(at, samples); return all(v.getValue(), v.getDerivative()); }, question.toArray());
        }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 60_000, failed = 0;
        Map<String, java.util.function.IntConsumer> parts = new LinkedHashMap<>();
        parts.put("days, weeks and days of the year", CalendarParity::days);
        parts.put("names of months", CalendarParity::months);
        parts.put("texts of dates and dates of Java", CalendarParity::texts);
        parts.put("dates by days and years, clocks next to each other", CalendarParity::clocks);
        parts.put("clocks some time later", CalendarParity::readings);
        parts.put("durations, angles and intervals", CalendarParity::others);
        parts.put("numbers with derivatives between samples", CalendarParity::moving);
        parts.put("weeks, clocks some seconds later and decimal numbers", CalendarParity::weeks);
        parts.put("the first and the last days that can be counted", CalendarParity::lastDays);
        parts.put("the order of times and their products", CalendarParity::offsets);
        try (RustContext context = new RustContext(Setup.orekitData())) {
            SCALES = DataContext.getDefault().getTimeScales();
            CLOCKS = new TimeScale[] {SCALES.getTAI(), SCALES.getTT(), SCALES.getTDB(), SCALES.getTCG(), SCALES.getTCB(), SCALES.getGPS(), SCALES.getBDT(), SCALES.getUTC()};
            int seed = 0;
            for (var part : parts.entrySet()) {
                r = Seeds.random(seed++);
                questions.clear();
                answers.clear();
                part.getValue().accept(n);
                List<String> got = RustDates.calendar(context, questions);
                // the text begins with the end of a line
                long differ = got.size() - 1 != answers.size() ? 1 : 0, refused = 0;
                for (int i = 0, shown = 0; i < Math.min(answers.size(), got.size() - 1); i++) {
                    if (!answers.get(i).contains("|")) refused++;
                    if (answers.get(i).equals(got.get(i + 1))) continue;
                    differ++;
                    if (shown++ < 8) System.out.printf("  %s%n    Orekit %s%n    Rust   %s%n", questions.get(i), answers.get(i), got.get(i + 1));
                }
                Counted.values(answers.size());
                if (differ > 0) failed++;
                System.out.printf("%s %s: %,d questions, of which Orekit refuses %,d; %,d answers differ%n", differ == 0 ? "PASS" : "FAIL", part.getKey(), questions.size(), refused, differ);
            }
        }
        System.out.println(failed == 0 ? "ALL IDENTICAL" : failed + " TESTS FAILED");
        System.exit(failed == 0 ? 0 : 1);
    }
}
