//! Places and turns with derivatives, for the Java side.
use super::fields::{for_kind, Numbers, Results, Row};
use crate::coordinates::{FieldPlace, FieldRotation, FieldTracking, FieldTurn, StampedPlace, StampedTurn, Triple};
use crate::math::Convention::{FrameTransform, VectorOperator};
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use super::slice;

/// Numbers that are given for each item of [`orekit_rs_field_places`]: four places, four weights, a time and what the date is shifted by.
const PLACES: usize = 42;
/// The same for [`orekit_rs_field_turns`]: two turns, two pairs of places, a place, a time, what the date is shifted by and the three rows of a vector.
const TURNS: usize = 20 + 36 + 9 + 2 + 9;
const PLACE_RESULTS: usize = 326;
const TURN_RESULTS: usize = 326;
/// Plain numbers of each item: four weights, a time, a share, and a tolerance and a sign for turns.
const PLAIN: usize = 8;

/// How many numbers the functions of places (0, 1) and turns (2, 3) take and give for each item, and how many plain ones they take (4).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_coordinate_count(what: i32) -> usize { [PLACES, PLACE_RESULTS, TURNS, TURN_RESULTS, PLAIN].get(what as usize).copied().unwrap_or(0) }

fn places<T: Row>(x: &mut Numbers, date: Epoch, exact: TimeOffset, p: &[f64; PLAIN], r: &mut Results) {
    let b: [FieldPlace<T>; 4] = std::array::from_fn(|_| x.place());
    let (a, [dt, shift]): ([T; 4], [T; 2]) = (x.some(), x.some());
    let [w0, w1, w2, w3, seconds, share, ..] = *p;
    let w = [w0, w1, w2, w3];
    let plain = b.map(FieldPlace::plain);
    for place in [
        b[0] - b[1], -b[0], b[0].by(a[0]), b[0].times(w0), FieldPlace::of_fixed(a[0], plain[0]), FieldPlace::fixed(plain[1]), FieldPlace::new(b[0].position, b[0].velocity),
        FieldPlace::sum([a[0], a[1]], [b[0], b[1]]), FieldPlace::sum([a[0], a[1], a[2]], [b[0], b[1], b[2]]), FieldPlace::sum(a, b),
        FieldPlace::sum_of([w0, w1], [b[0], b[1]]), FieldPlace::sum_of([w0, w1, w2], [b[0], b[1], b[2]]), FieldPlace::sum_of(w, b),
        FieldPlace::sum_fixed([a[0], a[1]], [plain[0], plain[1]]), FieldPlace::sum_fixed([a[0], a[1], a[2]], [plain[0], plain[1], plain[2]]), FieldPlace::sum_fixed(a, plain),
        b[0].shifted(seconds), b[0].shifted_by(dt), b[0].normalized(), b[0].cross(b[1]), FieldPlace::from(b[0].first()), FieldPlace::from(b[0].second()),
    ] { r.place(place); }
    let one = b[0].moving();
    for v in [one.position, one.velocity, one.acceleration] { for v in v.0 { r.all([v.v, v.d]); } }
    let two = b[0].accelerating();
    for v in [two.position, two.velocity, two.acceleration] { for v in v.0 { r.all([v.v, v.d, v.dd]); } }
    for v in [b[0].position_shifted_by(dt), b[0].momentum(), b[0].angular_velocity(), FieldPlace::estimate_velocity(b[0].position, b[1].position, seconds)] { r.vector(v); }
    match b[0].blend(b[1], a[0] - a[0].value() + share) { Some(p) => r.place(p), None => r.nothing::<T>(9) }
    let (u, v) = (b[0].position, b[1].position);
    r.vector(Triple::from_angles(a[0], a[1]));
    r.vector(u.cross_fixed(plain[1][0]));
    r.all([u.alpha(), u.delta(), u.dot_fixed(plain[1][0])]);
    for angle in [u.angle_to(v), u.angle_to_fixed(plain[1][0])] { match angle { Some(a) => r.put(a), None => r.nothing::<T>(1) } }
    match u.unit() { Some(u) => r.vector(u), None => r.nothing::<T>(3) }
    // at a date
    let at = FieldEpoch::from(date).shifted_by(shift);
    let stamped = b[0].at(at);
    let mut stamp = |s: StampedPlace<T>| { r.put(s.at.since_epoch(date)); r.place(s.place); };
    for s in [stamped.shifted(seconds), stamped.shifted_by(dt), stamped.shifted_exact(exact), StampedPlace::fixed(date, plain[0])] { stamp(s); }
    let (moving, accelerating) = (stamped.moving().at.since_epoch(date), stamped.accelerating().at.since_epoch(date));
    r.all([moving.v, moving.d, accelerating.v, accelerating.d, accelerating.dd]);
    let t = FieldTracking::<T>::fixed(w0, w1, w2);
    r.all([t.azimuth, t.elevation, t.range]);
}

fn turns<T: Row>(x: &mut Numbers, date: Epoch, exact: TimeOffset, p: &[f64; PLAIN], r: &mut Results) {
    let (a, b): (FieldTurn<T>, FieldTurn<T>) = (x.turn(), x.turn());
    let [u1, u2, v1, v2, place]: [FieldPlace<T>; 5] = std::array::from_fn(|_| x.place());
    let [dt, shift] = x.some();
    let rodrigues = [x.some(), x.some(), x.some()];
    let [_, _, _, _, seconds, _, tolerance, sign] = *p;
    for turn in [a.revert(), a.after(b), a.without(b), a.shifted_by(dt), a.shifted_by(T::from(seconds)), FieldTurn::fixed(&a.plain()), FieldTurn::uniform(a.rotation, a.rate),
        FieldTurn::from(a.first()), FieldTurn::from(a.second()), FieldTurn::from_modified_rodrigues(rodrigues), FieldTurn::IDENTITY.after(a)] { r.turn(turn); }
    match FieldTurn::aligning([u1, u2], [v1, v2], tolerance) { Some(t) => r.turn(t), None => r.nothing::<T>(10) }
    for q in a.first().0 { r.all([q.v, q.d]); }
    for q in a.second().0 { r.all([q.v, q.d, q.dd]); }
    let (q, s) = (a.rotation, b.rotation);
    let none = FieldRotation([T::from(f64::NAN); 4]);
    for q in [a.rotation_shifted_by(dt), q.compose(s, VectorOperator), q.compose(s, FrameTransform), q.compose_inverse(s, VectorOperator), q.compose_inverse(s, FrameTransform),
        FieldRotation::normalized(q.0.map(|q| q * 2.0)), FieldRotation::fixed(q.plain()), FieldRotation::from_axis_angle(a.rate, dt, VectorOperator).unwrap_or(none),
        FieldRotation::from_axis_angle(a.rate, dt, FrameTransform).unwrap_or(none), FieldRotation::between(u1.position, u2.position).unwrap_or(none)] { r.all(q.0); }
    r.vector(FieldTurn::estimate_rate(q, s, dt));
    for convention in [VectorOperator, FrameTransform] { r.vector(q.axis(convention)); }
    r.all([q.angle(), q.distance(s)]);
    let fixed = place.plain();
    for v in [q.apply(place.position), q.apply_inverse(place.position), q.apply_fixed(fixed[0]), q.apply_inverse_fixed(fixed[0])] { r.vector(v); }
    for row in q.matrix() { r.all(row); }
    for row in a.modified_rodrigues(sign) { r.all(row); }
    for p in [a.apply(place), a.apply_fixed(fixed)] { r.place(p); }
    // at a date
    let at = FieldEpoch::from(date).shifted_by(shift);
    let turn = a.at(at);
    let mut stamp = |s: StampedTurn<T>| { r.put(s.at.since_epoch(date)); r.turn(s.turn); };
    for s in [turn.shifted(seconds), turn.shifted_by(dt), turn.shifted_exact(exact), turn.revert(), turn.after(b), turn.without(b), StampedTurn::fixed(date, &a.plain())] { stamp(s); }
    let seen = a.apply_at(&place.at(at));
    r.put(seen.at.since_epoch(date));
    r.place(seen.place);
}

/// What can be done with places, for `n` items that each have numbers, a date, an exact time and plain numbers.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_coordinate_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_places(kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], p: *const [f64; PLAIN], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [[i64; 2]; 2], p: *const [f64; PLAIN], out: *mut f64) { unsafe { run::<T>(n, [PLACES, PLACE_RESULTS], x, dates, p, out, places::<T>) } }
    unsafe { for_kind!(kind, all(n, x, dates, p, out)) }
}

/// What can be done with turns.
/// # Safety
/// As for [`orekit_rs_field_places`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_turns(kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], p: *const [f64; PLAIN], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [[i64; 2]; 2], p: *const [f64; PLAIN], out: *mut f64) { unsafe { run::<T>(n, [TURNS, TURN_RESULTS], x, dates, p, out, turns::<T>) } }
    unsafe { for_kind!(kind, all(n, x, dates, p, out)) }
}

type Work = fn(&mut Numbers, Epoch, TimeOffset, &[f64; PLAIN], &mut Results);

unsafe fn run<T: Row>(n: usize, [given, results]: [usize; 2], x: *const f64, dates: *const [[i64; 2]; 2], p: *const [f64; PLAIN], out: *mut f64, work: Work) {
    let (given, results) = (given * T::SIZE, results * T::SIZE);
    let (x, dates, p) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(p, n)) };
    let offset = |[seconds, attos]: [i64; 2]| TimeOffset { seconds, attos };
    for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
        let mut r = Results(out);
        work(&mut Numbers(&x[i * given..][..given]), Epoch(offset(dates[i][0])), offset(dates[i][1]), &p[i], &mut r);
        r.end();
    }
}
