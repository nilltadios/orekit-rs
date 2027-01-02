//! Changes of frame with derivatives, for the Java side.
use super::fields::{for_kind, Numbers, Results, Row};
use crate::coordinates::{FieldPlace, FieldTurn};
use crate::frames::{Chain, Conditions, FieldKinematicTransform, FieldStaticTransform, FieldTransform, FieldTransformGenerator};
use crate::math::field_line::FieldLine;
use crate::math::line::Line;
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use super::slice;

/// Numbers of a change of frame.
const CHANGE: usize = 19;
/// Numbers that are given for each item of [`orekit_rs_field_changes`]: two changes, a place and a time.
const CHANGES: usize = 2 * CHANGE + 9 + 1;
/// Ten full changes, three with rates and seven without, eight vectors, three lines with two numbers each, a place and a velocity, the first matrix, three places and the second matrix.
const CHANGE_RESULTS: usize = 10 * CHANGE + 3 * 13 + 7 * 7 + 6 * 3 + 2 * 6 + 1 + 3 + 6 + 36 + 3 * 9 + 2 * 81;
/// The most samples of an interpolation; each has what its date is shifted by and a change.
const MOST: usize = 8;
const SAMPLE: usize = 1 + CHANGE;
/// The most dates of a generator; each gives a time and a change.
const DATES: usize = 12;

/// Numbers and results of changes (0, 1), numbers of a sample (2), the most samples (3), results of an interpolation (4), the most dates of a generator (5), and the
/// numbers for one of them (6).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_change_count(what: i32) -> usize { [CHANGES, CHANGE_RESULTS, SAMPLE, MOST, CHANGE, DATES, 1 + CHANGE].get(what as usize).copied().unwrap_or(0) }

pub(super) fn change<T: Row>(x: &mut Numbers) -> FieldTransform<T> { FieldTransform { place: x.place(), turn: x.turn() } }

pub(super) fn put_change<T: Row>(r: &mut Results, t: FieldTransform<T>) { r.place(t.place); r.turn(t.turn); }

pub(super) fn put_kinematic<T: Row>(r: &mut Results, t: FieldKinematicTransform<T>) {
    r.vector(t.translation);
    r.vector(t.velocity);
    r.all(t.rotation.0);
    r.vector(t.rate);
}

pub(super) fn put_static<T: Row>(r: &mut Results, t: FieldStaticTransform<T>) { r.vector(t.translation); r.all(t.rotation.0); }

fn changes<T: Row>(x: &mut Numbers, seconds: f64, r: &mut Results) {
    let (a, b): (FieldTransform<T>, FieldTransform<T>) = (change(x), change(x));
    let (p, dt): (FieldPlace<T>, T) = (x.place(), x.next());
    let plain = p.plain();
    let (position, velocity) = (a.place.position, a.place.velocity);
    for t in [a.then(&b), a.inverse(), a.freeze(), a.shifted(seconds), a.shifted_by(dt), FieldTransform::fixed(&a.plain()), FieldTransform::IDENTITY.then(&a), a.then(&FieldTransform::IDENTITY),
        FieldPlace::new(position, velocity).into(), FieldTurn::uniform(a.turn.rotation, a.turn.rate).into()] { put_change(r, t); }
    let (ka, kb) = (a.kinematic(), b.kinematic());
    for t in [ka.then(&kb), ka.inverse(), FieldKinematicTransform::fixed(&ka.plain())] { put_kinematic(r, t); }
    let (sa, sb) = (a.at_rest(), b.at_rest());
    for t in [sa.then(&sb), sa.inverse(), sa.static_inverse(), a.static_shifted_by(dt), FieldStaticTransform::fixed(&sa.plain()), FieldStaticTransform::IDENTITY.then(&sa), ka.at_rest()] { put_static(r, t); }
    for v in [sa.position(p.position), sa.position_fixed(plain[0]), sa.vector(p.position), sa.vector_fixed(plain[0]), a.plain().field_position(p.position), a.plain().field_vector(p.position)] { r.vector(v); }
    let line = FieldLine::through(p.position, p.velocity);
    let mut put_line = |line: Option<FieldLine<T>>| match line { Some(l) => { r.vector(l.origin); r.vector(l.direction); } None => r.nothing::<T>(6) };
    put_line(line.and_then(|l| sa.line(&l)));
    put_line(if (plain[1] - plain[0]).norm_sq() == 0.0 { None } else { sa.line_fixed(&Line::through(plain[0], plain[1])) });
    match line { Some(l) => { r.put(l.abscissa(p.acceleration)); r.vector(l.at(dt)); } None => r.nothing::<T>(4) }
    let (p1, v1) = ka.position_velocity(p.position, p.velocity);
    for v in [p1, v1] { r.vector(v); }
    for row in ka.jacobian() { r.all(row); }
    for place in [a.apply(p), a.apply_fixed(plain), a.plain().field_apply(p)] { r.place(place); }
    for row in a.jacobian() { r.all(row); }
    for row in a.plain().jacobian() { r.all(row.map(T::from)); }
}

/// What can be done with changes of frame, for `n` items that each have numbers and a time without derivatives.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_change_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_changes(kind: i32, n: usize, x: *const f64, seconds: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, seconds: *const f64, out: *mut f64) {
        let (x, seconds, out) = unsafe { (slice::from_raw_parts(x, n * CHANGES * T::SIZE), slice::from_raw_parts(seconds, n), slice::from_raw_parts_mut(out, n * CHANGE_RESULTS * T::SIZE)) };
        for ((x, &seconds), out) in x.chunks_exact(CHANGES * T::SIZE).zip(seconds).zip(out.chunks_exact_mut(CHANGE_RESULTS * T::SIZE)) {
            let mut r = Results(out);
            changes::<T>(&mut Numbers(x), seconds, &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, seconds, out)) }
}

pub(super) fn epoch([seconds, attos]: [i64; 2]) -> Epoch { Epoch(TimeOffset { seconds, attos }) }

/// The change of frame at the last of `m + 1` dates from those at the others, for `n` items; `conditions` are how much is used of translations and rotations.
/// # Safety
/// As for [`orekit_rs_field_changes`]; the last date has only what it is shifted by.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_interpolate_changes(kind: i32, n: usize, m: usize, x: *const f64, dates: *const [i64; 2], conditions: *const [i32; 2], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, m: usize, x: *const f64, dates: *const [i64; 2], conditions: *const [i32; 2], out: *mut f64) {
        let given = (m * SAMPLE + 1) * T::SIZE;
        let (x, dates, conditions) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n * (m + 1)), slice::from_raw_parts(conditions, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * CHANGE * T::SIZE) }.chunks_exact_mut(CHANGE * T::SIZE).enumerate() {
            let (mut x, dates, mut r) = (Numbers(&x[i * given..][..given]), &dates[i * (m + 1)..][..m + 1], Results(out));
            // the first number of each sample is what Orekit's date is shifted by, which does not count
            let samples: Vec<_> = dates[..m].iter().map(|&date| { x.next::<T>(); (epoch(date), change::<T>(&mut x)) }).collect();
            let at = FieldEpoch::from(epoch(dates[m])).shifted_by(x.next());
            let [translation, rotation] = conditions[i].map(|c| c as usize);
            match FieldTransform::interpolate(&samples, &at, Conditions { translation, rotation }) { Some(t) => put_change(&mut r, t), None => r.nothing::<T>(CHANGE) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, m, x, dates, conditions, out)) }
}

/// The changes of frame that a generator with `neighbors` and `step` makes from one that goes on with constant accelerations from a date (the first of three; the second is
/// the existing one if `existing` is not 0, the third the one that is wanted). Returns how many there are.
/// # Safety
/// `x` must point to a change of frame, `out` to as many rows of a time since the first date and a change as [`orekit_rs_field_change_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_generate_changes(kind: i32, x: *const f64, dates: &[[i64; 2]; 3], existing: i32, neighbors: usize, step: f64, out: *mut f64) -> usize {
    unsafe fn all<T: Row>(x: *const f64, dates: &[[i64; 2]; 3], existing: i32, neighbors: usize, step: f64, out: *mut f64) -> usize {
        let (x, out) = unsafe { (slice::from_raw_parts(x, CHANGE * T::SIZE), slice::from_raw_parts_mut(out, DATES * (1 + CHANGE) * T::SIZE)) };
        let (t, [from, known, date]) = (change::<T>(&mut Numbers(x)), dates.map(epoch));
        let made = FieldTransformGenerator { neighbors, step }.generate((existing != 0).then_some(known), date, |at| t.shifted_by(at.since_epoch(from)));
        for ((date, t), out) in made.iter().zip(out.chunks_exact_mut((1 + CHANGE) * T::SIZE)) {
            let mut r = Results(out);
            r.put(T::from(date.since(from)));
            put_change(&mut r, *t);
        }
        made.len()
    }
    unsafe { for_kind!(kind, all(x, dates, existing, neighbors, step, out)) }
}

