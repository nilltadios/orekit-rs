//! States of satellites with derivatives, for the Java side.
use super::field_frames::{epoch, put_change};
use super::field_orbits::{describe as put_orbit, ORBIT};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::coordinates::{FieldAbsolute, StampedPlace};
use crate::frames::FieldTree;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::errors::Error;
use crate::propagation::field::{AlongFrame, FieldLaw, Extra, FieldAttitude, FieldPath, FieldState, Interpolator, Named, Part};
use crate::propagation::Variables;
use crate::time::{Dated, Epoch, FieldEpoch, Interpolation};
use super::slice;
use std::sync::Arc;

/// Numbers that are given for a state: a place, elements with their rates, the attraction of the central body, what the date is shifted by, an attitude and what its date is shifted by, the
/// mass and its rate, three times three further numbers and as many rates.
pub(super) const GIVEN: usize = 9 + 12 + 2 + 11 + 2 + 18;
/// What is chosen for a state: how its path is made (3 for a free one), the set of elements and the kind of angle, the frames of path and attitude, how many numbers have each of three names,
/// and how many rates: -1 for none at all, and from 10 on another thing with the rest as its value, from 20 on one of another type.
pub(super) const CHOICES: usize = 11;
/// Numbers that say all about a state.
pub(super) const STATE: usize = 4 + ORBIT + 12 + 12 + 2 + 2 * 15;
/// Results for a pair of states.
const RESULTS: usize = 8 * STATE + 4 + 19 + 7 + 3 + 10 + 2 * 12;
const NAMES: [&str; 3] = ["one", "two", "three"];

/// How many numbers a state takes (0), how many choices (1), and what [`orekit_rs_field_spacecraft`] (2) and [`orekit_rs_field_spacecraft_between`] (3) give for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_spacecraft_count(what: i32) -> usize { [GIVEN, CHOICES, RESULTS, STATE][what as usize] }

/// A state as it is given; none where its orbit cannot be made. As in Orekit path and attitude need not match if there is an orbit.
pub(super) fn read<T: Row>(growing: &Growing, x: &mut Numbers, dates: [Epoch; 2], choices: &[i32; CHOICES]) -> Option<FieldState<T>> {
    let place = x.place();
    let (values, rates): ([T; 6], [T; 6]) = (x.some(), x.some());
    let [mu, shift] = x.some();
    let turn = x.turn();
    let [turn_shift, mass, mass_rate] = x.some();
    let [numbers, slopes]: [[[T; 3]; 3]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| x.some()));
    let &[way, set, angle, frame, seen_from, ..] = choices;
    let [at, turned_at] = [(dates[0], shift), (dates[1], turn_shift)].map(|(date, shift)| FieldEpoch::from(date).shifted_by(shift));
    let [frame, seen_from] = [frame, seen_from].map(|f| growing.frames[f as usize]);
    let elements = FieldElements { variables: Variables::from_ids(set, angle).expect("kind of elements"), values };
    let on_orbit = |orbit: Option<FieldOrbit<T>>| FieldPath::on_orbit(&growing.tree, orbit?, frame).ok();
    let path = match way {
        0 => on_orbit(FieldOrbit::new(elements, at, mu).ok())?,
        1 => on_orbit(FieldOrbit::with_rates(elements, rates, at, mu).ok())?,
        2 => on_orbit(FieldOrbit::from_place(elements.variables, place, at, mu).ok())?,
        _ => FieldPath::Free(FieldAbsolute { frame, stamped: place.at(at) }),
    };
    let mut state = FieldState { path, attitude: FieldAttitude { frame: seen_from, stamped: turn.at(turned_at) }, mass, mass_rate, extra: Named::default(), rates: Named::default() };
    for (k, name) in NAMES.into_iter().enumerate() {
        match choices[5 + k] {
            -1 => {}
            n @ 0..10 => state = state.with(name, numbers[k][..n as usize].to_vec()),
            n @ 10..20 => state = state.with(name, Extra::Other(Arc::new(n - 10))),
            n => state = state.with(name, Extra::Other(Arc::new(i64::from(n - 20)))),
        }
        if let Ok(n) = usize::try_from(choices[8 + k]) { state = state.with_rate(name, &slopes[k][..n]); }
    }
    if state.orbit().is_some() { Some(state) } else { state.checked(&growing.tree).ok() }
}

/// Where a name stands and how many numbers it has, then these.
fn put_named<T: Row, V>(named: &Named<V>, in_order: bool, numbers: impl Fn(&V) -> Vec<T>, r: &mut Results) {
    for name in NAMES {
        let place = named.iter().position(|n| &**n.0 == name);
        r.put(T::from(place.map_or(-1.0, |i| if in_order { i as f64 } else { 0.0 })));
        let numbers = named.get(name).map(&numbers).unwrap_or_default();
        r.put(T::from(numbers.len() as f64));
        for k in 0..3 { r.put(numbers.get(k).copied().unwrap_or(T::ZERO)); }
    }
}

pub(super) fn describe<T: Row>(growing: &Growing, state: Result<&FieldState<T>, &Error>, date: Epoch, in_order: bool, r: &mut Results) {
    let Ok(state) = state else { return r.nothing::<T>(STATE) };
    let number = |frame| T::from(growing.frames.iter().position(|&f| f == frame).expect("a known frame") as f64);
    r.put(T::from(f64::from(u8::from(state.orbit().is_some()))));
    r.put(number(state.frame()));
    r.put(state.at().since_epoch(date));
    r.put(T::from(f64::from(u8::from(state.at().has_zero_field()))));
    put_orbit(state.orbit().cloned(), date, r);
    match state.path.position() { Ok(p) => r.vector(p), Err(_) => r.nothing::<T>(3) }
    match state.path.stamped() { Ok(s) => r.place(s.place), Err(_) => r.nothing::<T>(9) }
    r.put(number(state.attitude.frame));
    r.put(state.attitude.stamped.at.since_epoch(date));
    r.turn(state.attitude.stamped.turn);
    r.all([state.mass, state.mass_rate]);
    put_named(&state.extra, in_order, |extra| match extra {
        Extra::Numbers(numbers) => numbers.clone(),
        Extra::Other(thing) => vec![T::from(thing.downcast_ref::<i32>().map_or_else(|| 100.0 + *thing.downcast_ref::<i64>().expect("one of two types") as f64, |&n| f64::from(n)))],
    }, r);
    put_named(&state.rates, in_order, Vec::clone, r);
}

#[allow(clippy::too_many_arguments)]
fn pair<T: Row>(kind: i32, tree: &FieldTree<'_, T>, growing: &Growing, x: &mut Numbers, dates: [Epoch; 4], choices: &[[i32; CHOICES]; 2], to: i32, seconds: f64, r: &mut Results) {
    let given = x.0;
    let first = read::<T>(growing, x, [dates[0], dates[1]], &choices[0]);
    let second = read::<T>(growing, x, [dates[2], dates[3]], &choices[1]);
    let dt: T = x.next();
    let (Some(a), Some(b)) = (first, second) else { return r.nothing::<T>(RESULTS) };
    let (date, to, plain) = (dates[0], growing.frames[to as usize], &growing.tree);
    let mut put = |state: Result<FieldState<T>, Error>| describe(growing, state.as_ref(), date, true, r);
    put(Ok(a.clone()));
    put(FieldState::simple(tree, a.path.clone()));
    put(a.clone().with_attitude(plain, b.attitude));
    put(a.shifted(seconds));
    put(a.shifted_by(dt));
    put(a.plain(plain).and_then(|state| FieldState::fixed(&state)));
    // derivatives as by a transition matrix of 7 or 6 rows, which are those of the numbers that were given first
    let columns = T::SIZE - 1;
    for law in [None, Some(&AlongFrame(to) as &dyn FieldLaw<T>)] {
        let number = |i: usize, value: f64| {
            if if i == 6 { seconds < 0.0 } else { i >= columns } { return T::from(value); }
            let mut row = given[i * T::SIZE..][..T::SIZE].to_vec();
            row[0] = value;
            Numbers(&row).next()
        };
        put(if (1..=4).contains(&kind) { a.plain(plain).and_then(|state| FieldState::varied(tree, &state, law, number)) } else { Err(Error::refused("no numbers of this kind")) });
    }
    let flag = |yes: bool| T::from(f64::from(u8::from(yes)));
    let of = FieldState::new(plain, a.path.clone(), a.attitude, a.mass);
    r.all([flag(of.is_ok()), flag(a.is_compatible(&b).is_ok()), flag(b.is_compatible(&a).is_ok()), flag(NAMES.iter().all(|name| a.numbers(name).is_ok()))]);
    match a.transform() { Ok(t) => put_change(r, t), Err(_) => r.nothing::<T>(19) }
    match a.static_transform() { Ok(t) => { r.vector(t.translation); r.all(t.rotation.0); } Err(_) => r.nothing::<T>(7) }
    match a.path.position_in(tree, to) { Ok(p) => r.vector(p), Err(_) => r.nothing::<T>(3) }
    let stamped = |s: Result<StampedPlace<T>, Error>, r: &mut Results| match s { Ok(s) => { r.put(s.at.since_epoch(date)); r.place(s.place); } Err(_) => r.nothing::<T>(10) };
    stamped(a.path.stamped_in(tree, to), r);
    for turned in [a.attitude.in_frame(tree, to), FieldAttitude::aligned(tree, to, &a.at(), a.frame())] {
        match turned { Ok(turned) => { r.put(flag(turned.frame == to)); r.put(turned.stamped.at.since_epoch(date)); r.turn(turned.stamped.turn); } Err(_) => r.nothing::<T>(12) }
    }
}

/// What is asked of `n` pairs of states. `x` has for each pair both states and a time to shift by, `dates` those of path and attitude for both, `to` another frame, `seconds` a time without
/// derivatives.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_spacecraft_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_spacecraft(tree: &Growing, kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 4], choices: *const [[i32; CHOICES]; 2], to: *const i32, seconds: *const f64, out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(kind: i32, growing: &Growing, n: usize, x: *const f64, dates: *const [[i64; 2]; 4], choices: *const [[i32; CHOICES]; 2], to: *const i32, seconds: *const f64, out: *mut f64) {
        let (given, results) = ((2 * GIVEN + 1) * T::SIZE, RESULTS * T::SIZE);
        let (x, dates, choices) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n)) };
        let (to, seconds) = unsafe { (slice::from_raw_parts(to, n), slice::from_raw_parts(seconds, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            pair(kind, &tree, growing, &mut Numbers(&x[i * given..][..given]), dates[i].map(epoch), &choices[i], to[i], seconds[i], &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(kind, tree, n, x, dates, choices, to, seconds, out)) }
}

/// What is chosen for an interpolation: the frames of the state, its orbit, its place and its attitude; the points for the states, orbit, place, mass, attitude and other data, 0 for a part that
/// is not interpolated; the derivatives of places and of attitudes.
const RULES: usize = 12;

/// `n` interpolations between `m` states each. `x` has the states and what the date is shifted by, `dates` those of paths and attitudes and the one that is asked for, `limits` the thresholds of
/// the states and of all parts.
/// # Safety
/// As for [`orekit_rs_field_spacecraft`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_spacecraft_between(tree: &Growing, kind: i32, n: usize, m: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], rules: *const [i32; RULES], limits: *const [f64; 2], out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, n: usize, m: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], rules: *const [i32; RULES], limits: *const [f64; 2], out: *mut f64) {
        let (given, results) = ((m * GIVEN + 1) * T::SIZE, STATE * T::SIZE);
        let (x, dates, choices) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n * (2 * m + 1)), slice::from_raw_parts(choices, n * m)) };
        let (rules, limits) = unsafe { (slice::from_raw_parts(rules, n), slice::from_raw_parts(limits, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut x, dates) = (Numbers(&x[i * given..][..given]), &dates[i * (2 * m + 1)..]);
            let samples: Option<Vec<_>> = (0..m).map(|k| read::<T>(growing, &mut x, [dates[2 * k], dates[2 * k + 1]].map(epoch), &choices[i * m + k])).collect();
            let date = epoch(dates[2 * m]);
            let at = FieldEpoch::from(date).shifted_by(x.next());
            let [frames @ .., own, orbit, free, mass, attitude, extra, moving, turning] = rules[i];
            let [frame, orbit_in, free_in, attitude_in] = frames.map(|f| growing.frames[f as usize]);
            let by = |points: i32| (points > 0).then_some(Interpolation { points: points as usize, threshold: limits[i][1] });
            let part = |points, frame, derivatives: i32| by(points).map(|rules| Part { frame, rules, derivatives: derivatives as usize });
            let how = Interpolator {
                frame, rules: Interpolation { points: own as usize, threshold: limits[i][0] }, orbit: part(orbit, orbit_in, moving), free: part(free, free_in, moving),
                mass: by(mass), attitude: part(attitude, attitude_in, turning), extra: by(extra),
            };
            let found = samples.and_then(|samples| how.state(&tree, &samples, &at).ok()).ok_or_else(|| Error::told("no samples"));
            let mut r = Results(out);
            describe(growing, found.as_ref(), date, false, &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, m, x, dates, choices, rules, limits, out)) }
}
