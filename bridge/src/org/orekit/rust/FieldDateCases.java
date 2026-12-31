package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.hipparchus.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.util.FastMath;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.time.clocks.PolynomialClockModel;
import org.orekit.utils.IERSConventions;

import static java.lang.foreign.ValueLayout.*;

/** The part of {@link FieldTimeParity} about dates with derivatives, time scales at such dates, and the Earth orientation there. */
final class FieldDateCases {
    /** Names of the scales by number, in the order of the Rust side. */
    static final String[] SCALES = {"TAI", "TT", "TDB", "TCG", "TCB", "GPS", "BDT", "UTC", "UT1", "GMST", "GLONASS", "clock that counts", "clock ahead of a scale", "GST", "QZSS", "NavIC"};

    private final FieldTimeParity p;
    private final EnvironmentCheck c;
    private final RustContext rust;
    private final TimeScales ts;
    private final List<UTCTAIOffset> leaps;
    private final MemorySegment clocks;

    // the clocks of the last two scales
    private static final int EPOCH_SCALE = 7, REFERENCE_SCALE = 2;
    private static final double COUNT = 1234.5, DRIFT = 1.25e-7;
    private static final double[] TERMS = {1.5e-3, -2.25e-9, 3.5e-17};
    private final AbsoluteDate epoch, reference;

    FieldDateCases(FieldTimeParity p) {
        this.p = p;
        this.c = p.c;
        try { rust = new RustContext(Setup.orekitData()); } catch (java.io.IOException e) { throw new IllegalStateException(e); }
        // the leap seconds are there only now
        ts = DataContext.getDefault().getTimeScales();
        leaps = ts.getUTC().getUTCTAIOffsets();
        epoch = new AbsoluteDate(2015, 3, 4, 5, 6, 7.125, ts.getUTC());
        reference = new AbsoluteDate(2020, 1, 1, 0, 0, 0.5, ts.getTT());
        clocks = c.allocate(11);
        long[] integers = {epoch.getSeconds(), epoch.getAttoSeconds(), reference.getSeconds(), reference.getAttoSeconds(), EPOCH_SCALE, REFERENCE_SCALE};
        for (int i = 0; i < 6; i++) clocks.setAtIndex(JAVA_LONG, i, integers[i]);
        double[] doubles = {COUNT, DRIFT, TERMS[0], TERMS[1], TERMS[2]};
        for (int i = 0; i < 5; i++) clocks.setAtIndex(JAVA_DOUBLE, 6 + i, doubles[i]);
    }

    /** A clock model keeps what it gives for the first type of numbers, so there is a new one for each. */
    TimeScale[] scales() {
        TimeScale[] s = {ts.getTAI(), ts.getTT(), ts.getTDB(), ts.getTCG(), ts.getTCB(), ts.getGPS(), ts.getBDT(), ts.getUTC(),
            ts.getUT1(IERSConventions.IERS_2010, true), ts.getGMST(IERSConventions.IERS_2010, true), ts.getGLONASS(), null, null, ts.getGST(), ts.getQZSS(), ts.getNavIC()};
        s[11] = new SatelliteClockScale("count", epoch, s[EPOCH_SCALE], COUNT, DRIFT);
        s[12] = new ClockTimeScale("clock", s[REFERENCE_SCALE], new PolynomialClockModel(reference, "clock", TERMS));
        return s;
    }

    /** Dates over the whole range of use, many of them near leap seconds, and some that are none. */
    AbsoluteDate date(TimeScale scale) {
        var r = c.random;
        TimeOffset part = new TimeOffset(0L, r.nextLong(1_000_000_000_000_000_000L));
        return switch (r.nextInt(12)) {
            case 0, 1, 2 -> new AbsoluteDate(new TimeOffset(r.nextLong(-1_300_000_000L, 1_000_000_000L), 0L).add(part));
            case 3 -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy(r.nextDouble() * 6 - 3);
            case 4 -> new AbsoluteDate(new TimeOffset(r.nextLong(-200_000_000_000L, 200_000_000_000L), 0L).add(part));
            case 5 -> TimeParity.edge(r, scale);
            case 6 -> {
                UTCTAIOffset leap = leaps.get(r.nextInt(leaps.size()));
                AbsoluteDate end = r.nextBoolean() ? leap.getDate() : leap.getValidityStart();
                yield r.nextBoolean() ? end.shiftedBy(new TimeOffset(0L, r.nextLong(-2, 3))) : leap.getDate().shiftedBy(leap.getLeap().toDouble() * 1.1 * r.nextDouble());
            }
            case 7 -> leaps.get(r.nextInt(leaps.size())).getDate().shiftedBy((double) r.nextInt(-62, 3));
            // before 1972, when UTC drifted
            case 8 -> new AbsoluteDate(new TimeOffset(r.nextLong(-1_240_000_000L, -883_000_000L), 0L).add(part));
            case 9 -> new AbsoluteDate(new TimeOffset(r.nextLong(-800_000_000L, 900_000_000L), 0L));
            case 10 -> AbsoluteDate.J2000_EPOCH.shiftedBy(p.special(3));
            default -> switch (r.nextInt(8)) { case 0 -> AbsoluteDate.PAST_INFINITY; case 1 -> AbsoluteDate.FUTURE_INFINITY; case 2 -> new AbsoluteDate(TimeOffset.NaN); default -> new AbsoluteDate(new TimeOffset(c.uniform(-8e8, 9e8))); };
        };
    }

    /** What happens to one item. */
    private final class Item<T extends CalculusFieldElement<T>> {
        final double[] x, plain;
        final long[] integers = new long[RustFieldDates.COUNTS];
        final AbsoluteDate[] dates = new AbsoluteDate[3];

        Item(FieldKind<T> kind, TimeScale[] scales, int i) {
            var r = c.random;
            int first = i % scales.length, second = r.nextInt(scales.length);
            for (int k = 0; k < 3; k++) dates[k] = date(scales[first]);
            // equal dates, and dates that are close to each other
            if (i % 5 == 0) dates[1] = dates[0];
            if (i % 5 == 1) dates[1] = dates[0].shiftedBy(p.special(1));
            if (i % 7 == 0) dates[2] = dates[r.nextInt(2)];
            // farther away than some ten million years the seconds of a clock with an acceleration overflow, and beyond the age of the universe Orekit cannot halve a duration
            for (int k = 0; k < 3; k++) if (dates[k].isFinite() && Math.abs(dates[k].getSeconds() / 2) > 500_000_000_000_000L) dates[k] = epoch;
            for (int k = 0; k < 3; k++) { integers[2 * k] = dates[k].getSeconds(); integers[2 * k + 1] = dates[k].getAttoSeconds(); }
            integers[6] = first; integers[7] = second;
            integers[8] = i % 3 == 0 ? r.nextInt(-200_000, 200_000) : r.nextInt(2_430_000, 2_470_000);
            integers[9] = r.nextInt(-500, 4000);
            integers[10] = r.nextInt(7);
            integers[11] = i % 9 == 0 ? r.nextLong() : r.nextLong(-1_000_000, 1_000_000);
            // the largest numbers of days, hours and minutes that fit, towards the epoch
            if (i % 27 == 1) {
                long size = UNITS[(int) (integers[10] %= 3)].toSeconds(1), limit = (Long.MAX_VALUE - size / 2) / size + (i % 2 == 0 ? 0 : 1);
                integers[11] = dates[0].getSeconds() > 0 ? -limit : limit;
            }
            integers[12] = r.nextInt(4) == 0 ? 0 : r.nextInt(-900, 900);
            // binary time codes: mostly the length that the preamble asks for, sometimes without the agreed epoch
            int first8 = (r.nextInt(5) == 0 ? r.nextInt(256) : r.nextBoolean() ? 0x10 : 0x20) & 0x7F | r.nextInt(16) | (r.nextInt(3) == 0 ? 0x80 : 0), second8 = r.nextInt(128);
            int length = 1 + (first8 >> 2 & 3) + (first8 & 3) + (first8 < 0x80 ? 0 : (second8 >> 5 & 3) + (second8 >> 2 & 7));
            integers[13] = first8 | second8 << 8 | (r.nextInt(10) == 0 ? r.nextInt(18) : length) << 16 | (r.nextInt(8) == 0 ? 1 << 24 : 0);
            integers[14] = r.nextInt(4) == 0 ? r.nextLong() & 0xFFFFFFFFFFFFL : r.nextLong();
            double[] sizes = {0, 0, 0, i % 4 == 0 ? 1e9 : 1e4, 9e4, 7e8, 30};
            x = new double[RustFieldDates.GIVEN * kind.size];
            for (int k = 0; k < RustFieldDates.GIVEN; k++) {
                System.arraycopy(p.numbers(kind.size, 1, sizes[k]), 0, x, k * kind.size, kind.size);
                if (k < 3) {
                    // dates have the derivatives that a constructor leaves
                    T shift = kind.read(x, k * kind.size).getAddendum();
                    kind.write(kind.field.getZero().add(i % 6 == 0 ? kind.field.getZero() : shift), x, k * kind.size);
                }
                if (k == 6) x[k * kind.size] += i % 2 == 0 ? 2000 : 1900;
            }
            if (i % 10 == 0) {
                System.arraycopy(x, 0, x, kind.size, kind.size);
                int k = kind.size + r.nextInt(kind.size);
                if (kind.size > 1 && i % 20 == 0 && k > kind.size) x[k] = r.nextBoolean() ? Math.nextUp(x[k]) : Math.nextUp(Math.nextUp(x[k]));
                kind.write(kind.field.getZero().add(kind.read(x, kind.size).getAddendum()), x, kind.size);
            }
            plain = new double[] {i % 8 == 0 ? p.special(1e5) : p.special(1e3), r.nextInt(4) == 0 ? 0.5 : 1e-9, p.special(1e7), 0};
            // dates exactly as far apart as the tolerance
            if (i % 15 == 1) plain[1] = Math.abs(dates[0].durationFrom(dates[1]));
        }

        FieldAbsoluteDate<T> at(FieldKind<T> kind, int k) { return new FieldAbsoluteDate<>(kind.field, dates[k]).shiftedBy(kind.read(x, k * kind.size)); }
    }

    private static final TimeUnit[] UNITS = {TimeUnit.DAYS, TimeUnit.HOURS, TimeUnit.MINUTES, TimeUnit.SECONDS, TimeUnit.MILLISECONDS, TimeUnit.MICROSECONDS, TimeUnit.NANOSECONDS};

    /** All results in the order of the Rust side. */
    private <T extends CalculusFieldElement<T>> double[] results(FieldKind<T> kind, TimeScale[] scales, Item<T> item) {
        Field<T> field = kind.field;
        FieldAbsoluteDate<T> a = item.at(kind, 0), b = item.at(kind, 1), d = item.at(kind, 2), none = new FieldAbsoluteDate<>(field, new AbsoluteDate(TimeOffset.NaN));
        List<T> x = new ArrayList<>();
        for (int k = 3; k < RustFieldDates.GIVEN; k++) x.add(kind.read(item.x, k * kind.size));
        T elapsed = x.get(0), seconds = x.get(1), milliseconds = x.get(2), year = x.get(3);
        TimeScale scale = scales[(int) item.integers[6]], pivot = scales[(int) item.integers[7]];
        int day = (int) item.integers[8], week = (int) item.integers[9], minutes = (int) item.integers[12];
        TimeUnit unit = UNITS[(int) item.integers[10]];
        long count = item.integers[11];
        double[] q = item.plain;
        AbsoluteDate plain = a.toAbsoluteDate(), other = b.toAbsoluteDate();
        boolean finite = plain.isFinite();
        DateTimeComponents reading = a.getComponents(scale);
        DateTimeComponents local = finite ? a.getComponents(minutes, scale) : reading;
        FieldAbsoluteDate<T> apparent;
        try { apparent = new FieldAbsoluteDate<>(a, q[0], scale); } catch (OrekitIllegalArgumentException e) { apparent = none; }
        List<FieldAbsoluteDate<T>> dates = List.of(
            new FieldAbsoluteDate<>(plain, elapsed), a.shiftedBy(q[0]), a.shiftedBy(new TimeOffset(q[2])), a.shiftedBy(elapsed), a.shiftedBy(count, unit),
            apparent, FieldAbsoluteDate.createJDDate(day, seconds, scale), FieldAbsoluteDate.createJDDate(day, seconds, scale, pivot),
            FieldAbsoluteDate.createMJDDate(day, seconds, scale), FieldAbsoluteDate.createGPSDate(week, milliseconds, scale), FieldAbsoluteDate.createJulianEpoch(year, ts), FieldAbsoluteDate.createBesselianEpoch(year, ts),
            FieldAbsoluteDate.createMedian(a, b), FieldAbsoluteDate.getPastInfinity(field), FieldAbsoluteDate.getFutureInfinity(field),
            finite ? new FieldAbsoluteDate<>(field, reading, scale) : none,
            new FieldAbsoluteDate<>(field, plain.shiftedBy(plain.accurateOffsetFrom(other, scale))),
            unsegmented(b, item.integers[13], item.integers[14], none), new FieldAbsoluteDate<>(field, ((SatelliteClockScale) scales[11]).dateAtCount(q[2])));
        FieldUnivariateDerivative1<T> moving = a.toFUD1Field().durationFrom(other);
        FieldUnivariateDerivative2<T> accelerating = a.toFUD2Field().durationFrom(other);
        List<T> numbers = new ArrayList<>();
        for (FieldAbsoluteDate<T> date : dates) numbers.add(derivatives(date));
        numbers.addAll(List.of(a.durationFrom(b), a.durationFrom(other), a.durationFrom(b, unit), a.durationFrom(other, unit), a.offsetFrom(b, scale),
            a.getJD(scale), a.getMJD(scale), dayOfYear(a, scale), scale.offsetFromTAI(a), pivot.offsetFromTAI(a), a.timeScalesOffset(scale, pivot), scale.getLeap(a),
            moving.getValue(), moving.getFirstDerivative(), accelerating.getValue(), accelerating.getFirstDerivative(), accelerating.getSecondDerivative(),
            field.getZero().newInstance(((SatelliteClockScale) scales[11]).countAtDate(plain))));
        boolean[] flags = {a.isBefore(b), a.isAfter(b), a.isBeforeOrEqualTo(b), a.isAfterOrEqualTo(b), a.isCloseTo(b, q[1]), a.isBetween(b, d), a.isBetweenOrEqualTo(b, d),
            a.equals(b), a.hasZeroField(), scale.insideLeap(a)};
        long sum = 0;
        for (int k = 0; k < flags.length; k++) if (flags[k]) sum |= 1L << k;
        TimeOffset leap = scale.getLeap(plain), units = new TimeOffset(count, unit);
        List<Long> integers = new ArrayList<>();
        for (FieldAbsoluteDate<T> date : dates) { integers.add(date.toAbsoluteDate().getSeconds()); integers.add(date.toAbsoluteDate().getAttoSeconds()); }
        integers.addAll(List.of(sum, (long) Integer.signum(a.compareTo(b)), (long) scale.minuteDuration(a), leap.getSeconds(), leap.getAttoSeconds(),
            bits(local.getTime().getSecondsInLocalDay()), bits(finite ? local.getTime().getSecondsInUTCDay() : local.getTime().getSplitSecondsInLocalDay().subtract(new TimeOffset(60L * minutes, 0L)).toDouble())));
        integers.addAll(fields(reading)); integers.addAll(fields(local));
        integers.addAll(List.of(plain.durationFrom(other, unit), units.getSeconds(), units.getAttoSeconds(), bits(plain.getJD(scale))));
        double[] row = Arrays.copyOf(kind.row(numbers), RustFieldDates.row(kind));
        int at = numbers.size() * kind.size;
        if (at + 2 * integers.size() != row.length) throw new IllegalStateException("the Rust side has another number of results");
        for (long v : integers) { row[at++] = v >> 32; row[at++] = v & 0xFFFFFFFFL; }
        return row;
    }

    private <T extends CalculusFieldElement<T>> FieldAbsoluteDate<T> unsegmented(FieldAbsoluteDate<T> epoch, long code, long bytes, FieldAbsoluteDate<T> none) {
        byte[] time = new byte[(int) (code >> 16 & 0xFF)];
        for (int i = 0; i < time.length; i++) time[i] = (byte) (bytes >> 8 * (i % 8));
        try { return FieldAbsoluteDate.parseCCSDSUnsegmentedTimeCode((byte) code, (byte) (code >> 8), time, code >> 24 != 0 ? null : epoch, new FieldAbsoluteDate<>(epoch.getField(), ts.getCcsdsEpoch())); }
        catch (OrekitException | ArrayIndexOutOfBoundsException e) { return none; }
    }

    /** Orekit throws an exception for the infinite past, where Rust goes on. */
    private static <T extends CalculusFieldElement<T>> T dayOfYear(FieldAbsoluteDate<T> date, TimeScale scale) {
        try { return date.getDayOfYear(scale); }
        catch (OrekitIllegalArgumentException e) {
            if (!date.toAbsoluteDate().equals(AbsoluteDate.PAST_INFINITY)) throw e;
            return date.durationFrom(AbsoluteDate.J2000_EPOCH).divide(86400.0);
        }
    }

    /** The number that carries the derivatives of a date, which nothing shows for all dates. */
    @SuppressWarnings("unchecked")
    private static <T extends CalculusFieldElement<T>> T derivatives(FieldAbsoluteDate<T> date) {
        try {
            var f = FieldAbsoluteDate.class.getDeclaredField("fieldOffset");
            f.setAccessible(true);
            return (T) f.get(date);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private static long bits(double v) { return Double.isNaN(v) ? 0 : Double.doubleToRawLongBits(v); }

    private static List<Long> fields(DateTimeComponents t) {
        TimeOffset s = t.getTime().getSplitSecond();
        return List.of((long) t.getDate().getYear(), (long) t.getDate().getMonth(), (long) t.getDate().getDay(), (long) t.getTime().getHour(), (long) t.getTime().getMinute(), s.getSeconds(), s.getAttoSeconds());
    }

    <T extends CalculusFieldElement<T>> void dates(FieldKind<T> kind, int n) {
        TimeScale[] scales = scales();
        List<Item<T>> items = new ArrayList<>();
        for (int i = 0; i < n; i++) items.add(new Item<>(kind, scales, i));
        MemorySegment xs = c.rows(n, i -> items.get(i).x), ps = c.rows(n, i -> items.get(i).plain), integers = c.allocate((long) n * RustFieldDates.COUNTS), out = c.allocate((long) n * RustFieldDates.row(kind));
        for (int i = 0; i < n; i++) MemorySegment.copy(items.get(i).integers, 0, integers, JAVA_LONG, 8L * i * RustFieldDates.COUNTS, RustFieldDates.COUNTS);
        RustFieldDates.dates(rust, clocks, kind, n, xs, integers, ps, out);
        c.compare("dates and scales, " + kind.name, n, out, i -> results(kind, scales, items.get(i)));
    }

    /** Earth orientation for all conventions. */
    <T extends CalculusFieldElement<T>> void orientation(FieldKind<T> kind, int n) {
        for (IERSConventions conventions : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) {
            EOPHistory all = FramesFactory.getEOPHistory(conventions, true), history = tides ? all.getEOPHistoryWithoutCachedTidalCorrection() : all;
            List<FieldAbsoluteDate<T>> dates = new ArrayList<>();
            double[][] shifts = new double[n][], offsets = new double[n][];
            List<EOPEntry> days = all.getEntries();
            for (int i = 0; i < n; i++) {
                AbsoluteDate d = switch (i % 4) {
                    case 0 -> date(ts.getUTC());
                    // on a day, at the ends, and days with a leap second and those next to it
                    case 1 -> days.get(i % 8 == 1 ? c.random.nextInt(days.size()) : c.random.nextBoolean() ? c.random.nextInt(4) : days.size() - 1 - c.random.nextInt(4)).getDate().shiftedBy(p.special(2));
                    case 2 -> leaps.get(leaps.size() - 1 - c.random.nextInt(27)).getDate().shiftedBy(c.uniform(-3, 3) * 86400);
                    default -> all.getStartDate().shiftedBy(c.uniform(0, all.getEndDate().durationFrom(all.getStartDate())));
                };
                T shift = kind.field.getZero().add(kind.read(p.numbers(kind.size, 1, 0), 0).getAddendum());
                shifts[i] = new double[kind.size];
                kind.write(shift, shifts[i], 0);
                // strange numbers cannot be the offset of a scale without being rounded
                double offset = i % 2 == 0 ? 32.184 : c.uniform(-38, -10);
                offsets[i] = new double[] {new TimeOffset(offset).toDouble() == offset ? offset : 32.184};
                dates.add(new FieldAbsoluteDate<>(kind.field, d).shiftedBy(shift));
            }
            MemorySegment epochs = RustTles.epochs(c.arena, dates.stream().map(FieldAbsoluteDate::toAbsoluteDate).toList()), s = c.rows(n, i -> shifts[i]), o = c.rows(n, i -> offsets[i]);
            MemorySegment out = c.allocate((long) n * RustFieldDates.ORIENTATIONS * kind.size);
            try (RustContext earth = RustEarthFrames.context(Setup.orekitData(), conventions, tides)) {
                RustFieldDates.orientation(earth, kind, n, epochs, s, o, out);
            } catch (java.io.IOException e) { throw new IllegalStateException(e); }
            c.compare("Earth orientation, " + conventions + (tides ? " with tides, " : ", ") + kind.name, n, out, i -> kind.row(orientation(conventions, history, dates.get(i), offsets[i][0])));
        }
    }

    private <T extends CalculusFieldElement<T>> List<T> orientation(IERSConventions conventions, EOPHistory history, FieldAbsoluteDate<T> d, double offset) {
        // a scale with this offset stands for UT1
        TimeScale ut1 = new ConstantOffsetTimeScale("UT1", new TimeOffset(offset));
        double rounded = ut1.offsetFromTAI(d.toAbsoluteDate()).toDouble();
        if (rounded != offset) throw new IllegalStateException("the offset is rounded");
        FieldPoleCorrection<T> pole = history.getPoleCorrection(d);
        T[] equinox = history.getEquinoxNutationCorrection(d), origin = history.getNonRotatingOriginNutationCorrection(d);
        FieldBodiesElements<T> e = conventions.getNutationArguments(ut1, ts).evaluateAll(d);
        T zero = d.getField().getZero();
        List<T> all = new ArrayList<>(List.of(history.getUT1MinusUTC(d), history.getLOD(d), pole.getXp(), pole.getYp(), equinox[0], equinox[1], origin[0], origin[1],
            conventions.getGMSTFunction(ut1, ts).value(d), conventions.getGMSTRateFunction(ut1, ts).value(d), conventions.getEarthOrientationAngleFunction(ut1, ts.getTAI()).value(d)));
        all.addAll(List.of(e.getGamma(), e.getL(), e.getLPrime(), e.getF(), e.getD(), e.getOmega(), e.getLMe(), e.getLVe(), e.getLE(), e.getLMa(), e.getLJu(), e.getLSa(), e.getLUr(), e.getLNe(), e.getPa()));
        all.addAll(List.of(e.getGammaDot(), e.getLDot(), e.getLPrimeDot(), e.getFDot(), e.getDDot(), e.getOmegaDot(), e.getLMeDot(), e.getLVeDot(), e.getLEDot(), e.getLMaDot(), e.getLJuDot(), e.getLSaDot(), e.getLUrDot(), e.getLNeDot(), e.getPaDot()));
        return all;
    }

    <T extends CalculusFieldElement<T>> void speed(FieldKind<T> kind) {
        int n = 2_000;
        TimeScale[] scales = scales();
        List<FieldAbsoluteDate<T>> dates = new ArrayList<>();
        double[][] shifts = new double[n][];
        for (int i = 0; i < n; i++) {
            shifts[i] = new double[kind.size];
            for (int k = 1; k < kind.size; k++) shifts[i][k] = c.uniform(0.1, 0.9);
            T shift = kind.field.getZero().add(kind.read(shifts[i], 0).getAddendum());
            kind.write(shift, shifts[i], 0);
            dates.add(new FieldAbsoluteDate<>(kind.field, new AbsoluteDate(new TimeOffset(c.uniform(0, 7e8)))).shiftedBy(shift));
        }
        MemorySegment epochs = RustTles.epochs(c.arena, dates.stream().map(FieldAbsoluteDate::toAbsoluteDate).toList()), s = c.rows(n, i -> shifts[i]), out = c.allocate((long) n * kind.size);
        for (int k : new int[] {2, 7, 8, 9}) {
            TimeScale scale = scales[k];
            EnvironmentCheck.speed("offset of " + SCALES[k] + ", " + kind.name, n, () -> {
                double sum = 0;
                for (FieldAbsoluteDate<T> d : dates) sum += scale.offsetFromTAI(d).getReal();
                if (sum == 1) throw new IllegalStateException();
            }, () -> RustFieldDates.offsets(rust, clocks, kind, k, n, epochs, s, out));
        }
    }
}
