//! Dates and time scales with derivatives, and the Earth orientation at such dates, for the Java side.
use super::fields::{for_kind, write_rows, Row};
use super::{scale, Context};
use crate::clocks::Clock;
use crate::frames::earth_rotation_angle;
use crate::time::{ClockScale, DateTime, Epoch, FieldEpoch, FieldScale, SatelliteClock, Scale, TimeOffset, Unit};
use super::slice;

/// The clocks that scales 11 and 12 are kept by.
#[repr(C)]
pub struct Clocks {
    /// Epoch of the clock that counts, and reference date of the polynomial.
    epoch: [i64; 2], reference: [i64; 2],
    /// Scales in which the first has its epoch, and which the second is ahead of.
    scales: [i64; 2],
    count: f64, drift: f64, terms: [f64; 3],
}

fn date([seconds, attos]: [i64; 2]) -> Epoch { Epoch(TimeOffset { seconds, attos }) }

/// Scales by number, where 10 is GLONASS, 11 and 12 are those of the clocks, and the last three those of Galileo, QZSS and NavIC, which run like GPS.
fn with_scales<R>(ctx: &Context, c: &Clocks, ids: [i64; 2], f: impl FnOnce([Scale; 2], &SatelliteClock) -> R) -> R {
    let dut1 = |d| ctx.earth.eop.at(d).ut1_utc;
    let plain = |id: i64| match id {
        10 => Scale::Glonass(&ctx.earth.utc),
        13..=15 => Scale::Gps,
        _ => scale(ctx, id as i32, &dut1).unwrap_or(Scale::Tai),
    };
    let satellite = SatelliteClock::new(date(c.epoch), plain(c.scales[0]), c.count, c.drift);
    let clock = Clock::Polynomial { reference: Some(date(c.reference).into()), terms: c.terms.to_vec() };
    let clock = ClockScale { reference: plain(c.scales[1]), clock: &clock };
    f(ids.map(|id| match id { 11 => Scale::Satellite(&satellite), 12 => Scale::Clock(&clock), _ => plain(id) }), &satellite)
}

/// How many dates, other numbers and plain integers [`orekit_rs_field_dates`] gives for each item, and how many numbers [`orekit_rs_field_orientation`] gives.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_date_results(what: i32) -> usize { [DATES, NUMBERS, INTEGERS, ORIENTATION].get(what as usize).copied().unwrap_or(0) }

const DATES: usize = 19;
const NUMBERS: usize = 18;
const INTEGERS: usize = 25;
const ORIENTATION: usize = 41;
/// Numbers and integers for each item.
const GIVEN: usize = 7;
const COUNTS: usize = 15;

type Results<T> = ([FieldEpoch<T>; DATES], [T; NUMBERS], [i64; INTEGERS]);

fn dates<T: Row>(ctx: &Context, clocks: &Clocks, x: &[T; GIVEN], i: &[i64; COUNTS], p: &[f64; 4]) -> Results<T> {
    let [s0, s1, s2, elapsed, seconds, milliseconds, year] = *x;
    let [a, b, c] = [([i[0], i[1]], s0), ([i[2], i[3]], s1), ([i[4], i[5]], s2)].map(|(d, shift)| FieldEpoch { date: date(d), shift });
    let (day, week, count, minutes) = (i[8] as i32, i[9] as i32, i[11], i[12] as i32);
    let unit = [Unit::Days, Unit::Hours, Unit::Minutes, Unit::Seconds, Unit::Milliseconds, Unit::Microseconds, Unit::Nanoseconds][i[10] as usize];
    // a binary time code: its preamble and length, and its bytes, which start again when there are more
    let (code, bytes) = (i[13].to_le_bytes(), i[14].to_le_bytes());
    let time: Vec<u8> = bytes.into_iter().cycle().take(code[2].into()).collect();
    with_scales(ctx, clocks, [i[6], i[7]], |[scale, pivot], satellite| {
        let ut1 = |d: &FieldEpoch<T>| ctx.earth.eop.ut1_utc(d);
        let (field, other) = (FieldScale::with_ut1(scale, &ut1), FieldScale::with_ut1(pivot, &ut1));
        let not_a_date = FieldEpoch::from(Epoch(TimeOffset::NAN));
        let reading = a.reading(scale);
        let local = if a.date.is_finite() { scale.to_date_time_from(a.date, minutes) } else { reading };
        let dates = [
            FieldEpoch::after(a.date, elapsed), a.shifted(p[0]), a.shifted_exact(TimeOffset::from_f64(p[2])), a.shifted_by(elapsed), a.shifted_exact(TimeOffset::of(count, unit)),
            FieldEpoch::from_apparent(&a, p[0], scale).unwrap_or(not_a_date), FieldEpoch::from_julian_date(day, seconds, scale), FieldEpoch::from_julian_date_by(day, seconds, &field, &other),
            FieldEpoch::from_modified_julian_date(day, seconds, scale), FieldEpoch::from_gps(week, milliseconds, scale), FieldEpoch::from_julian_epoch(year), FieldEpoch::from_besselian_epoch(year),
            FieldEpoch::median(&a, &b), FieldEpoch::PAST_INFINITY, FieldEpoch::FUTURE_INFINITY,
            if a.date.is_finite() { FieldEpoch::from_reading(&reading, scale) } else { not_a_date },
            FieldEpoch::from(a.date.shifted_exact(a.date.apparently_since(b.date, scale))),
            FieldEpoch::from_unsegmented([code[0], code[1]], &time, (code[3] == 0).then_some(b)).unwrap_or(not_a_date), satellite.date_at_count(p[2]).into(),
        ];
        let (moving, accelerating) = (a.moving().since_epoch(b.date), a.accelerating().since_epoch(b.date));
        let numbers = [
            a.since(&b), a.since_epoch(b.date), a.since_in(&b, unit), a.since_epoch_in(b.date, unit), a.apparently_since(&b, scale),
            a.julian_date(scale), a.modified_julian_date(scale), a.day_of_year(scale), field.offset_from_tai(&a), other.offset_from_tai(&a), field.ahead_of(&other, &a), field.leap(&a),
            moving.v, moving.d, accelerating.v, accelerating.d, accelerating.dd, T::from(satellite.count_at_date(a.date)),
        ];
        let flags = [a.is_before(&b), a.is_after(&b), a.is_before_or_equal_to(&b), a.is_after_or_equal_to(&b), a.is_close_to(&b, p[1]), a.is_between(&b, &c), a.is_between_or_equal_to(&b, &c),
            a == b, a.has_zero_field(), scale.is_inside_leap(a.date)];
        let flags = flags.iter().enumerate().fold(0, |sum, (k, &flag)| sum | i64::from(flag) << k);
        let fields = |t: &DateTime| [t.date.year.into(), t.date.month.into(), t.date.day.into(), t.hour.into(), t.minute.into(), t.second.seconds, t.second.attos];
        let (r, l, leap, whole) = (fields(&reading), fields(&local), scale.leap(a.date), a.date.since_exact(b.date).rounded(unit));
        let bits = |v: f64| if v.is_nan() { 0 } else { v.to_bits() as i64 };
        let integers = [flags, a.compare(&b) as i64, scale.minute_duration(a.date), leap.seconds, leap.attos, bits(local.seconds_in_day()), bits(local.seconds_in_utc_day(minutes)),
            r[0], r[1], r[2], r[3], r[4], r[5], r[6], l[0], l[1], l[2], l[3], l[4], l[5], l[6], whole, TimeOffset::of(count, unit).seconds, TimeOffset::of(count, unit).attos, bits(a.date.julian_date(scale))];
        (dates, numbers, integers)
    })
}

/// For each of `n` items, seven numbers, fifteen integers and four plain numbers, writes what dates give: numbers with the derivatives of all dates, the numbers, then the
/// seconds and attoseconds of the dates and the integers, each in two halves.
/// # Safety
/// The arrays must have as many items as said, `out` as many as [`orekit_rs_field_date_results`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_dates(ctx: &Context, clocks: &Clocks, kind: i32, n: usize, x: *const f64, i: *const [i64; COUNTS], p: *const [f64; 4], out: *mut f64) {
    unsafe fn run<T: Row>(ctx: &Context, clocks: &Clocks, n: usize, x: *const f64, i: *const [i64; COUNTS], p: *const [f64; 4], out: *mut f64) {
        let row = (DATES + NUMBERS) * T::SIZE + 2 * (2 * DATES + INTEGERS);
        let (x, i, p) = unsafe { (slice::from_raw_parts(x, n * GIVEN * T::SIZE), slice::from_raw_parts(i, n), slice::from_raw_parts(p, n)) };
        for (k, out) in unsafe { slice::from_raw_parts_mut(out, n * row) }.chunks_exact_mut(row).enumerate() {
            let (dates, numbers, integers) = dates(ctx, clocks, &std::array::from_fn(|g| T::read(&x[(k * GIVEN + g) * T::SIZE..])), &i[k], &p[k]);
            let (first, rest) = out.split_at_mut((DATES + NUMBERS) * T::SIZE);
            for (number, out) in dates.iter().map(|d| d.shift).chain(numbers).zip(first.chunks_exact_mut(T::SIZE)) { number.write(out); }
            for (v, out) in dates.iter().flat_map(|d| [d.date.0.seconds, d.date.0.attos]).chain(integers).zip(rest.chunks_exact_mut(2)) {
                (out[0], out[1]) = ((v >> 32) as f64, (v & 0xFFFF_FFFF) as f64);
            }
        }
    }
    unsafe { for_kind!(kind, run(ctx, clocks, n, x, i, p, out)) }
}

/// Offsets of a scale from TAI at `n` dates, which are integers as everywhere and numbers with their derivatives.
/// # Safety
/// The arrays must have as many items as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_offsets(ctx: &Context, clocks: &Clocks, kind: i32, id: i32, n: usize, epochs: *const [i64; 2], shifts: *const f64, out: *mut f64) {
    unsafe fn run<T: Row>(ctx: &Context, clocks: &Clocks, id: i32, n: usize, epochs: *const [i64; 2], shifts: *const f64, out: *mut f64) {
        let (epochs, shifts) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(shifts, n * T::SIZE)) };
        let out = unsafe { slice::from_raw_parts_mut(out, n * T::SIZE) };
        with_scales(ctx, clocks, [id.into(); 2], |[scale, _], _| {
            let ut1 = |d: &FieldEpoch<T>| ctx.earth.eop.ut1_utc(d);
            let scale = FieldScale::with_ut1(scale, &ut1);
            for ((&epoch, shift), out) in epochs.iter().zip(shifts.chunks_exact(T::SIZE)).zip(out.chunks_exact_mut(T::SIZE)) {
                scale.offset_from_tai(&FieldEpoch { date: date(epoch), shift: T::read(shift) }).write(out);
            }
        });
    }
    unsafe { for_kind!(kind, run(ctx, clocks, id, n, epochs, shifts, out)) }
}

/// Earth orientation at `n` dates: UT1-UTC, length of the day, pole, corrections of the nutation, pole offsets, then sidereal time, its rate and the rotation angle
/// for `ut1_tai`, and the arguments of nutation and their rates.
/// # Safety
/// The arrays must have as many items as said, `out` as many as [`orekit_rs_field_date_results`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_orientation(ctx: &Context, kind: i32, n: usize, epochs: *const [i64; 2], shifts: *const f64, ut1_tai: *const f64, out: *mut f64) {
    unsafe fn run<T: Row>(ctx: &Context, n: usize, epochs: *const [i64; 2], shifts: *const f64, ut1_tai: *const f64, out: *mut f64) {
        let (epochs, shifts, ut1_tai) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(shifts, n * T::SIZE), slice::from_raw_parts(ut1_tai, n)) };
        write_rows::<T, ORIENTATION, _>(unsafe { slice::from_raw_parts_mut(out, n * ORIENTATION * T::SIZE) }, 1, || (), |(), k| {
            let (eop, at) = (&ctx.earth.eop, FieldEpoch { date: date(epochs[k]), shift: T::read(&shifts[k * T::SIZE..]) });
            let ([x, y], [psi, epsilon], [dx, dy], c) = (eop.pole(&at), eop.equinox_corrections(&at), eop.celestial_pole_offsets(&at), eop.conventions);
            let first = [eop.ut1_utc(&at), eop.length_of_day(&at), x, y, psi, epsilon, dx, dy, c.sidereal_time_at(&at, ut1_tai[k]), c.sidereal_rate_at(&at, ut1_tai[k]), earth_rotation_angle(&at, ut1_tai[k])];
            let arguments = c.arguments_at::<T, 15>(&at, ut1_tai[k]).concat();
            std::array::from_fn(|i| if i < first.len() { first[i] } else { arguments[i - first.len()] })
        });
    }
    unsafe { for_kind!(kind, run(ctx, n, epochs, shifts, ut1_tai, out)) }
}
