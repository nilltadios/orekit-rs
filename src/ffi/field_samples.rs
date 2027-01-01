//! Interpolation of coordinates and orbits with derivatives, places in frames, and values that hold for some time, for the Java side.
use super::field_orbits::{describe, ORBIT};
use super::fields::{for_kind, Numbers, Results, Row};
use crate::coordinates::{FieldAbsolute, StampedPlace, StampedTurn};
use crate::ephemeris::Frame;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, FieldSpans, GiveUp, Limits, Timeline, Interpolation, TimeOffset};
use super::slice;
use crate::errors::Error;

/// Numbers of a sample: what its date is shifted by, and a place, a turn, or elements, their rates and the attraction of the central body.
const SAMPLE: usize = 14;
/// Two results for places, with and without a frame, one for turns, one for orbits.
const RESULTS: [usize; 3] = [2 * (1 + 9), 1 + 10, ORBIT];
/// What is chosen for each item: points, derivatives and, for orbits, the set of elements and the kind of angle of each sample as tens and ones.
const CHOICES: usize = 2 + MOST;
const MOST: usize = 8;
/// Numbers for places in frames: four places, four factors, a time and what both dates are shifted by.
const PLACES: usize = 4 * 9 + 4 + 3;
const PLACE_RESULTS: usize = 11 * 10 + 3;
/// Changes of a value, and numbers for each of them: what its two dates are shifted by.
const CHANGES: usize = 8;
/// After each change: how many values there are, the last date, and which value holds at each of the dates; at the end all of a range.
const SPAN_RESULTS: usize = CHANGES * (2 + 2 * CHANGES) + 1 + 2 * RANGE;
const RANGE: usize = 2 * CHANGES + 1;

/// Numbers for each sample (0), results for places (1), turns (2) and orbits (3), choices (4), the most samples (5), numbers and results for places in frames (6, 7),
/// changes (8) and results (9) for values that hold for some time.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_sample_count(what: i32) -> usize { [SAMPLE, RESULTS[0], RESULTS[1], RESULTS[2], CHOICES, MOST, PLACES, PLACE_RESULTS, CHANGES, SPAN_RESULTS][what as usize] }

fn epoch([seconds, attos]: [i64; 2]) -> Epoch { Epoch(TimeOffset { seconds, attos }) }

fn stamped<T: Row>(place: Option<StampedPlace<T>>, date: Epoch, r: &mut Results) {
    match place { Some(s) => { r.put(s.at.since_epoch(date)); r.place(s.place); } None => r.nothing::<T>(10) }
}

/// Interpolates at the last of the dates.
fn interpolate<T: Row>(what: usize, x: &mut Numbers, dates: &[[i64; 2]], choices: &[i32], threshold: f64, r: &mut Results) {
    let (last, dates) = dates.split_last().expect("a date");
    let at = |date: &[i64; 2], shift: T| FieldEpoch::from(epoch(*date)).shifted_by(shift);
    let samples: Vec<(FieldEpoch<T>, [T; SAMPLE - 1])> = dates.iter().map(|date| (at(date, x.next()), x.some())).collect();
    let (date, at) = (epoch(*last), at(last, x.next()));
    let (rules, derivatives) = (Interpolation { points: choices[0] as usize, threshold }, choices[1] as usize);
    match what {
        0 => {
            let places: Vec<_> = samples.iter().map(|(at, x)| read_place(x).at(*at)).collect();
            stamped(StampedPlace::interpolate(&places, &at, &rules, derivatives).ok(), date, r);
            let places: Vec<_> = places.into_iter().map(|stamped| FieldAbsolute { frame: Frame::Gcrf, stamped }).collect();
            stamped(FieldAbsolute::interpolate(&places, &at, &rules, derivatives).ok().map(|p| p.stamped), date, r);
        }
        1 => {
            let turns: Vec<_> = samples.iter().map(|(at, x)| read_turn(x).at(*at)).collect();
            match StampedTurn::interpolate(&turns, &at, &rules, derivatives) { Ok(s) => { r.put(s.at.since_epoch(date)); r.turn(s.turn); } Err(_) => r.nothing::<T>(11) }
        }
        _ => {
            let orbits: Option<Vec<_>> = samples.iter().zip(&choices[2..]).map(|((at, x), &set)| {
                let elements = FieldElements { variables: Variables::from_ids(set / 10, set % 10)?, values: x[..6].try_into().ok()? };
                FieldOrbit::with_rates(elements, x[6..12].try_into().ok()?, *at, x[12]).ok()
            }).collect();
            describe(orbits.and_then(|orbits| FieldOrbit::interpolate(&orbits, &at, &rules, derivatives).ok()), date, r);
        }
    }
}

fn read_place<T: Row>(x: &[T; SAMPLE - 1]) -> crate::coordinates::FieldPlace<T> {
    use crate::coordinates::{FieldPlace, Triple};
    let part = |i: usize| Triple([x[i], x[i + 1], x[i + 2]]);
    FieldPlace { position: part(0), velocity: part(3), acceleration: part(6) }
}

fn read_turn<T: Row>(x: &[T; SAMPLE - 1]) -> crate::coordinates::FieldTurn<T> {
    use crate::coordinates::{FieldRotation, FieldTurn, Triple};
    let part = |i: usize| Triple([x[i], x[i + 1], x[i + 2]]);
    FieldTurn { rotation: FieldRotation([x[0], x[1], x[2], x[3]]), rate: part(4), acceleration: part(7) }
}

/// Interpolates coordinates or orbits for `n` items that each have `m` samples and one more date, choices and how far outside of the samples the date may be.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_sample_count`] says; the date has only what it is shifted by.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_interpolate_samples(kind: i32, what: i32, n: usize, m: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], thresholds: *const f64, out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(what: usize, n: usize, m: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], thresholds: *const f64, out: *mut f64) {
        let (given, results) = ((m * SAMPLE + 1) * T::SIZE, RESULTS[what] * T::SIZE);
        let (x, dates, choices, thresholds) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n * (m + 1)), slice::from_raw_parts(choices, n), slice::from_raw_parts(thresholds, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            interpolate::<T>(what, &mut Numbers(&x[i * given..][..given]), &dates[i * (m + 1)..][..m + 1], &choices[i], thresholds[i], &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(what as usize, n, m, x, dates, choices, thresholds, out)) }
}

fn absolute<T: Row>(x: &mut Numbers, dates: &[[i64; 2]; 3], seconds: f64, r: &mut Results) {
    let places = [x.place(), x.place(), x.place(), x.place()];
    let ([a, b, c, d], [dt, shift, other_shift]): ([T; 4], [T; 3]) = (x.some(), x.some());
    let (date, other_date) = (epoch(dates[0]), epoch(dates[1]));
    let (at, other) = (FieldEpoch::from(date).shifted_by(shift), FieldEpoch::from(other_date).shifted_by(other_shift));
    let [p, q, s, t] = places.map(|place| FieldAbsolute { frame: Frame::Gcrf, stamped: place.at(at) });
    let mut put = |place: Option<FieldAbsolute<T, Frame>>| stamped(place.map(|p| p.stamped), date, r);
    put(Some(p.by(other, a)));
    put(FieldAbsolute::between(other, &p, &q));
    put(FieldAbsolute::sum(other, [a, b], [&p, &q]));
    put(FieldAbsolute::sum(other, [a, b, c], [&p, &q, &s]));
    put(FieldAbsolute::sum(other, [a, b, c, d], [&p, &q, &s, &t]));
    put(Some(p.shifted(seconds)));
    put(Some(p.shifted_by(dt)));
    put(Some(p.shifted_exact(epoch(dates[2]).0)));
    // from an orbit of another frame, a sum is refused
    put(FieldAbsolute::sum(other, [a, b], [&p, &FieldAbsolute { frame: Frame::Itrf, ..q.clone() }]));
    stamped(Some(p.stamped), date, r);
    stamped(Some(p.place_at(&other)), date, r);
    r.vector(p.position_at(&other));
}

/// What can be done with places in frames, for `n` items that each have numbers, two dates and an exact time, and a time.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_sample_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_absolute_places(kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 3], seconds: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [[i64; 2]; 3], seconds: *const f64, out: *mut f64) {
        let (given, results) = (PLACES * T::SIZE, PLACE_RESULTS * T::SIZE);
        let (x, dates, seconds) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(seconds, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            absolute::<T>(&mut Numbers(&x[i * given..][..given]), &dates[i], seconds[i], &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, dates, seconds, out)) }
}

/// What [`spans`] does with the values for dates with derivatives and for plain ones.
trait Holds<T: Row> {
    fn after(&mut self, at: FieldEpoch<T>, value: usize, erase: bool);
    fn before(&mut self, at: FieldEpoch<T>, value: usize, erase: bool);
    fn between(&mut self, from: FieldEpoch<T>, to: FieldEpoch<T>, value: usize);
    fn moved(&mut self, k: usize, to: FieldEpoch<T>, erase: bool) -> Result<(), Error>;
    fn limited(&mut self, limits: Limits);
    fn there(&mut self, at: &FieldEpoch<T>) -> Option<usize>;
    /// The values, and the dates at which they change.
    fn all(&self) -> (Vec<usize>, Vec<FieldEpoch<T>>);
    fn part(&mut self, from: &FieldEpoch<T>, to: &FieldEpoch<T>) -> Self;
}

impl<T: Row> Holds<T> for FieldSpans<usize, T> {
    fn after(&mut self, at: FieldEpoch<T>, value: usize, erase: bool) { self.change_after(at, value, erase); }
    fn before(&mut self, at: FieldEpoch<T>, value: usize, erase: bool) { self.change_before(at, value, erase); }
    fn between(&mut self, from: FieldEpoch<T>, to: FieldEpoch<T>, value: usize) { self.change_between(from, to, value); }
    fn moved(&mut self, k: usize, to: FieldEpoch<T>, erase: bool) -> Result<(), Error> { self.move_change(k, to, erase) }
    fn limited(&mut self, limits: Limits) { self.limit(limits); }
    fn there(&mut self, at: &FieldEpoch<T>) -> Option<usize> { self.find(at).ok().copied() }
    fn all(&self) -> (Vec<usize>, Vec<FieldEpoch<T>>) { (self.values().copied().collect(), self.changes().copied().collect()) }
    fn part(&mut self, from: &FieldEpoch<T>, to: &FieldEpoch<T>) -> Self { self.range(from, to) }
}

impl<T: Row> Holds<T> for Timeline<usize> {
    fn after(&mut self, at: FieldEpoch<T>, value: usize, erase: bool) { self.after(at.date, value, erase); }
    fn before(&mut self, at: FieldEpoch<T>, value: usize, erase: bool) { self.before(at.date, value, erase); }
    fn between(&mut self, from: FieldEpoch<T>, to: FieldEpoch<T>, value: usize) { self.between(from.date, to.date, value); }
    fn moved(&mut self, k: usize, to: FieldEpoch<T>, erase: bool) -> Result<(), Error> { self.move_change(k, to.date, erase) }
    fn limited(&mut self, limits: Limits) { self.limit(limits); }
    fn there(&mut self, at: &FieldEpoch<T>) -> Option<usize> { self.find(at.date).ok().copied() }
    fn all(&self) -> (Vec<usize>, Vec<FieldEpoch<T>>) { (self.spans().iter().map(|s| s.1).collect(), self.spans()[1..].iter().map(|s| s.0.into()).collect()) }
    fn part(&mut self, from: &FieldEpoch<T>, to: &FieldEpoch<T>) -> Self { self.range(from.date, to.date) }
}

/// Changes a value that is 0 at first to 1, 2 and so on. A change is made after its first date (0), before it (1) or between both (2), or takes all later (3) or
/// earlier (4) changes away; or one of the changes before moves to the first date (5), sometimes taking others away (6), and then its number is in the higher bits. The last three integers are how many values are kept
/// at most, or 0 without a limit, which are given up first, and for how many seconds, or -1.
fn spans<T: Row, S: Holds<T>>(mut spans: S, x: &mut Numbers, dates: &[[[i64; 2]; 2]; CHANGES], changes: &[i32; CHANGES + 3], r: &mut Results) {
    let all = dates.map(|dates| dates.map(|date| FieldEpoch::from(epoch(date)).shifted_by(x.next::<T>())));
    let origin = epoch(dates[0][0]);
    let put = |r: &mut Results, x: Option<usize>| r.put(T::from(x.map_or(f64::NAN, |x| x as f64)));
    let date = |r: &mut Results, at: Option<&FieldEpoch<T>>| match at { Some(at) => r.put(at.since_epoch(origin)), None => r.nothing::<T>(1) };
    let [count, give_up, range] = [CHANGES, CHANGES + 1, CHANGES + 2].map(|k| changes[k]);
    if count > 0 {
        let give_up = [GiveUp::Earliest, GiveUp::Latest, GiveUp::Farthest][give_up as usize];
        spans.limited(Limits { count: count as usize, range: if range < 0 { f64::INFINITY } else { f64::from(range) }, give_up });
    }
    for (i, (&[from, to], change)) in all.iter().zip(changes).enumerate() {
        match change & 15 {
            kind @ (0 | 3) => spans.after(from, i + 1, kind == 3),
            kind @ (1 | 4) => spans.before(from, i + 1, kind == 4),
            2 => spans.between(from, to, i + 1),
            kind => { let n = spans.all().1.len(); if n > 0 { let _ = spans.moved((change >> 4) as usize % n, from, kind == 6); } }
        }
        let (values, changes) = spans.all();
        put(r, Some(values.len()));
        date(r, changes.last());
        for at in all.as_flattened() { put(r, spans.there(at)); }
    }
    if spans.there(&all[0][0]).is_none() { return r.nothing::<T>(1 + 2 * RANGE); }
    let (values, changes) = spans.part(&all[0][0], &all[0][1]).all();
    put(r, Some(values.len()));
    for i in 0..RANGE { put(r, values.get(i).copied()); date(r, changes.get(i)); }
}

/// What holds when, for `n` items with changes that each have two dates with what they are shifted by; for a `kind` of -1 as `TimeSpanMap`, for plain dates.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_sample_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_spans(kind: i32, n: usize, x: *const f64, dates: *const [[[i64; 2]; 2]; CHANGES], changes: *const [i32; CHANGES + 3], out: *mut f64) {
    unsafe fn all<T: Row>(bare: bool, n: usize, x: *const f64, dates: *const [[[i64; 2]; 2]; CHANGES], changes: *const [i32; CHANGES + 3], out: *mut f64) {
        let (given, results) = (2 * CHANGES * T::SIZE, SPAN_RESULTS * T::SIZE);
        let (x, dates, changes) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(changes, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            let mut x = Numbers(&x[i * given..][..given]);
            if bare { spans::<T, _>(Timeline::always(0), &mut x, &dates[i], &changes[i], &mut r); } else { spans::<T, _>(FieldSpans::always(0), &mut x, &dates[i], &changes[i], &mut r); }
            r.end();
        }
    }
    unsafe { for_kind!(kind.max(0), all(kind < 0, n, x, dates, changes, out)) }
}
