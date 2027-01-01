//! Positions, motions and orbits with derivatives in other frames of a tree, for the Java side.
use super::field_frames::epoch;
use super::field_orbits::{describe, ORBIT};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::coordinates::{FieldAbsolute, StampedPlace, Triple};
use crate::frames::{FieldTree, Frame, FrameError};
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Numbers that are given for each item: a place, elements with their rates, the attraction of the central body, and what both dates are shifted by.
const GIVEN: usize = 9 + 12 + 3;
/// Places come with the time from the first date.
const RESULTS: usize = 3 + 6 + 9 + 2 * 10 + 3 + 2 * 10 + 3 + 2 * 3 + ORBIT;
/// What is chosen for each item: the frame of the place, that of the orbit, the one that is wanted, how the orbit is made, its set of elements and the kind of angle.
const CHOICES: usize = 6;

/// How many numbers [`orekit_rs_field_tree_states`] takes (0) and gives (1) for each item, and how many choices it takes (2).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_state_count(what: i32) -> usize { [GIVEN, RESULTS, CHOICES].get(what as usize).copied().unwrap_or(0) }

fn states<T: Row>(tree: &FieldTree<'_, T>, x: &mut Numbers, dates: [Epoch; 2], [place_in, orbit_in, to]: [Frame; 3], [way, set, angle]: [i32; 3], r: &mut Results) {
    let place = x.place();
    let (values, rates): ([T; 6], [T; 6]) = (x.some(), x.some());
    let [mu, shift, other_shift] = x.some();
    let (at, other) = (FieldEpoch::from(dates[0]).shifted_by(shift), FieldEpoch::from(dates[1]).shifted_by(other_shift));
    let vector = |v: Result<Triple<T>, FrameError>, r: &mut Results| match v { Ok(v) => r.vector(v), Err(_) => r.nothing::<T>(3) };
    let stamped = |s: Result<StampedPlace<T>, FrameError>, r: &mut Results| match s { Ok(s) => { r.put(s.at.since_epoch(dates[0])); r.place(s.place); } Err(_) => r.nothing::<T>(10) };
    vector(tree.position(place_in, to, &at, place.position), r);
    match tree.position_velocity(place_in, to, &at, place.position, place.velocity) { Ok((p, v)) => { r.vector(p); r.vector(v); } Err(_) => r.nothing::<T>(6) }
    match tree.state(place_in, to, &at, place) { Ok(p) => r.place(p), Err(_) => r.nothing::<T>(9) }
    let absolute = FieldAbsolute { frame: place_in, stamped: place.at(at) };
    stamped(tree.place(&absolute, to), r);
    stamped(tree.place_at(&absolute, &other, to), r);
    vector(tree.position_at(&absolute, &other, to), r);
    let Some(variables) = Variables::from_ids(set, angle) else { return r.unknown() };
    let elements = FieldElements { variables, values };
    let made = match way { 0 => FieldOrbit::new(elements, at, mu), 1 => FieldOrbit::with_rates(elements, rates, at, mu), _ => FieldOrbit::from_place(variables, place, at, mu) };
    let Some(orbit) = made else { return r.nothing::<T>(RESULTS - 41) };
    for date in [&at, &other] { vector(tree.orbit_position_at(&orbit, orbit_in, date, to), r); }
    stamped(tree.orbit_place(&orbit, orbit_in, to), r);
    stamped(tree.orbit_place_at(&orbit, orbit_in, &other, to), r);
    vector(tree.orbit_velocity(&orbit, orbit_in, to), r);
    describe(tree.orbit(&orbit, orbit_in, to).ok(), dates[0], r);
}

/// Places and orbits in other frames of a tree, for `n` items with numbers, two dates and choices, one after the other with one memory.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_state_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_tree_states(tree: &Growing, kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES], out: *mut f64) {
    unsafe fn all<T: Row>(growing: &Growing, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES], out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let (x, dates, choices) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            let [a, b, c, how @ ..] = choices[i];
            states(&tree, &mut Numbers(&x[i * given..][..given]), dates[i].map(epoch), [a, b, c].map(|f| growing.frames[f as usize]), how, &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, x, dates, choices, out)) }
}
