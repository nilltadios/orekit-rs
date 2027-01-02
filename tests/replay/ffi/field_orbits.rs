//! Orbits with derivatives, for the Java side.
use super::fields::{for_kind, Numbers, Results, Row};
use crate::frames::{FieldTree, Tree};
use crate::math::differences::Differences;
use crate::orbits::field::{Element, FieldElements, FieldOrbit};
use crate::covariance::SmoothStep;
use crate::coordinates::FieldPlace;
use crate::orbits::{blend, field_blend, Anomaly, Orbit};
use crate::propagation::field::Analytical;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, TimeOffset, Utc};
use super::slice;
use std::sync::OnceLock;

/// Numbers that are given for each item: elements and their rates, a place, other elements, two attractions of the central body, a time and what both dates are
/// shifted by.
const GIVEN: usize = 12 + 9 + 6 + 5;
/// Numbers that say all about an orbit.
pub(super) const ORBIT: usize = 27;
const RESULTS: usize = 13 * ORBIT + 6 + 2 * 20 + 2 * 3 + 5 + 6 * 36 + 9 + 3 + 3 * 6 + 14 + 6 * 6;
/// What is chosen for each item: how the orbit is made, its set of elements, the kind of angle, another set and another kind.
const CHOICES: usize = 5;

/// A tree with GCRF alone, for orbits that stay in their frame.
fn tree() -> &'static Tree<'static> {
    static TREE: OnceLock<Tree<'static>> = OnceLock::new();
    TREE.get_or_init(|| Tree::new(&Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").expect("a leap second")))
}

/// How many numbers [`orekit_rs_field_orbits`] takes (0) and gives (1) for each item, and how many choices it takes (2).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_orbit_count(what: i32) -> usize { [GIVEN, RESULTS, CHOICES].get(what as usize).copied().unwrap_or(0) }

const KINDS: [Anomaly; 3] = [Anomaly::Mean, Anomaly::Eccentric, Anomaly::True];

pub(super) fn describe<T: Row>(orbit: Option<FieldOrbit<T>>, date: Epoch, r: &mut Results) {
    let Some(orbit) = orbit else { return r.nothing::<T>(ORBIT) };
    let kind = orbit.variables.angle().map_or(0, |kind| kind as i32);
    let set = match orbit.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 };
    r.put(T::from(f64::from(set * 10 + kind)));
    r.all(orbit.values);
    r.all(orbit.rates);
    r.put(T::from(f64::from(u8::from(orbit.forced))));
    r.put(orbit.at.since_epoch(date));
    match orbit.position() { Some(p) => r.vector(p), None => r.nothing::<T>(3) }
    match orbit.place() { Some(p) => r.place(p), None => r.nothing::<T>(9) }
}

fn one<T: Row>(x: Option<T>, r: &mut Results) { match x { Some(x) => r.put(x), None => r.nothing::<T>(1) } }

/// Whatever has elements of all kinds.
trait Described { type Number: Row; fn both(&self, element: Element) -> [Option<Self::Number>; 2]; }

impl<T: Row> Described for FieldOrbit<T> { type Number = T; fn both(&self, element: Element) -> [Option<T>; 2] { [self.get(element), self.rate(element)] } }
impl Described for Orbit { type Number = f64; fn both(&self, element: Element) -> [Option<f64>; 2] { [self.get(element), self.rate(element)] } }

fn all_elements<O: Described>(orbit: Option<&O>, r: &mut Results) {
    use Element::*;
    for element in [SemiMajorAxis, Eccentricity, Inclination, Ex, Ey, Hx, Hy, Longitude(Anomaly::Mean), Longitude(Anomaly::Eccentric), Longitude(Anomaly::True)] {
        for x in orbit.map_or([None; 2], |orbit| orbit.both(element)) { one(x, r); }
    }
}

fn orbits<T: Row>(x: &mut Numbers, [date, other_date]: [Epoch; 2], exact: TimeOffset, choices: &[i32; CHOICES], seconds: f64, r: &mut Results) {
    let (values, rates): ([T; 6], [T; 6]) = (x.some(), x.some());
    let place = x.place();
    let others: [T; 6] = x.some();
    let [mu, gm, dt, shift, other_shift] = x.some();
    let [way, set, angle, other_set, other_angle] = *choices;
    let (Some(variables), Some(other_variables), Some(&other_kind)) = (Variables::from_ids(set, angle), Variables::from_ids(other_set, other_angle), KINDS.get(other_angle as usize)) else { return r.unknown() };
    let at = FieldEpoch::from(date).shifted_by(shift);
    let elements = FieldElements { variables, values };
    let made = match way {
        0 => FieldOrbit::new(elements, at, mu),
        1 => FieldOrbit::with_rates(elements, rates, at, mu),
        2 => FieldOrbit::from_place(variables, place, at, mu),
        3 => Orbit::with_rates(variables, elements.plain(), rates.map(T::value), mu.value()).and_then(|orbit| FieldOrbit::fixed(&orbit.convert(other_variables)?, date)),
        _ => FieldOrbit::with_rates_as(elements, rates, other_kind, at, mu),
    };
    describe(made.clone(), date, r);
    match FieldElements::from_place(variables, &place, mu) { Some(e) => r.all(e.values), None => r.nothing::<T>(6) }
    let Some(orbit) = made else { return r.nothing::<T>(RESULTS - ORBIT - 6) };
    all_elements(Some(&orbit), r);
    for kind in KINDS { one(orbit.angle(kind), r); one(orbit.angle_rate(kind), r); }
    r.all([orbit.mean_motion(), orbit.mean_motion_slope(), orbit.period()]);
    one(orbit.periapsis_radius(), r);
    one(orbit.apoapsis_radius(), r);
    for kind in KINDS {
        for rows in [orbit.jacobian(kind), orbit.jacobian_by_elements(kind)] { match rows { Some(rows) => for row in rows { r.all(row); }, None => r.nothing::<T>(36) } }
    }
    for set in 0..4 { describe(Variables::from_ids(set, 0).and_then(|to| orbit.convert(to)), date, r); }
    let cartesian = orbit.convert(Variables::Cartesian);
    all_elements(cartesian.as_ref(), r);
    describe(cartesian.and_then(|orbit| orbit.convert(other_variables)), date, r);
    for later in [orbit.shifted(seconds), orbit.shifted_by(dt), orbit.shifted_exact(exact)] { describe(later, date, r); }
    let then = FieldEpoch::from(other_date).shifted_by(other_shift);
    match orbit.place_at(&then) { Some(p) => r.place(p.place), None => r.nothing::<T>(9) }
    match orbit.position_at(&then) { Some(p) => r.vector(p), None => r.nothing::<T>(3) }
    describe(orbit.with_angle(other_kind), date, r);
    describe(orbit.without_forces(), date, r);
    let other = FieldOrbit::new(FieldElements { variables: other_variables, values: others }, at, mu);
    describe(other.and_then(|other| orbit.near(&other, other_variables)), date, r);
    for kind in KINDS {
        let mut rates = others;
        match orbit.add_kepler_rates(kind, gm, &mut rates) { Some(()) => r.all(rates), None => r.nothing::<T>(6) }
    }
    match orbit.plain() {
        Some((date, plain)) => { r.all(plain.values.map(T::from)); r.all(plain.rates.map(T::from)); r.all([T::from(plain.mu), orbit.at.since_epoch(date)]); }
        None => r.nothing::<T>(14),
    }
    describe(FieldTree::new(tree()).orbit(&orbit, Tree::GCRF, Tree::GCRF).ok(), date, r);
    for kind in KINDS {
        for wide in [variables, other_variables] {
            match (FieldElements { variables: wide, values: others }).with_angle(kind) { Some(e) => r.all(e.values), None => r.nothing::<T>(6) }
        }
    }
}

/// What can be done with orbits, for `n` items that each have numbers, two dates and an exact time, choices and a time.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_orbit_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_orbits(kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 3], choices: *const [i32; CHOICES], seconds: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [[i64; 2]; 3], choices: *const [i32; CHOICES], seconds: *const f64, out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let (x, dates, choices, seconds) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n), slice::from_raw_parts(seconds, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let [date, other, exact] = dates[i].map(|[seconds, attos]| TimeOffset { seconds, attos });
            let mut r = Results(out);
            orbits::<T>(&mut Numbers(&x[i * given..][..given]), [Epoch(date), Epoch(other)], exact, &choices[i], seconds[i], &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, dates, choices, seconds, out)) }
}

/// Numbers that say all about an orbit without derivatives, as for [`describe`] without the date, then its elements and rates, those of the same orbit in Cartesian coordinates, and how often to look for nodes.
const PLAIN: usize = 23 + 2 * 20 + 1;

/// Elements of all kinds and their rates, for `n` orbits given by a set, the angle of the given elements and that which they get, the elements, their rates and the attraction of the central body.
/// # Safety
/// `choices` must point to 3 numbers for each, `x` to 13 and `out` to 64.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_orbit_elements(n: usize, choices: *const [i32; 3], x: *const [f64; 13], out: *mut f64) {
    let (choices, x) = unsafe { (slice::from_raw_parts(choices, n), slice::from_raw_parts(x, n)) };
    for ((&[set, angle, kept], x), out) in choices.iter().zip(x).zip(unsafe { slice::from_raw_parts_mut(out, n * PLAIN) }.chunks_exact_mut(PLAIN)) {
        let mut r = Results(out);
        let part = |i: usize| std::array::from_fn(|k| x[i + k]);
        match Variables::from_ids(set, angle).zip(KINDS.get(kept as usize)).and_then(|(variables, &kept)| Orbit::with_rates_as(variables, part(0), part(6), kept, x[12])) {
            None => r.nothing::<f64>(PLAIN),
            Some(orbit) => {
                r.all(orbit.values);
                r.all(orbit.rates);
                r.put(f64::from(u8::from(orbit.forced)));
                r.put(orbit.mu);
                match orbit.acceleration() { Some(a) => for v in [orbit.position, orbit.velocity, a] { r.all([v.x, v.y, v.z]); }, None => r.nothing::<f64>(9) }
                all_elements(Some(&orbit), &mut r);
                all_elements(orbit.convert(Variables::Cartesian).as_ref(), &mut r);
                one(orbit.between_nodes().map(|t| 2.0 * t / 3.0), &mut r);
            }
        }
        r.end();
    }
}

/// Finite differences (none where an orbit has no acceleration) for `n` orbits as for [`orekit_rs_orbit_elements`]: how position, velocity and the semi-major axis change with elements given by a set and a kind of angle, and x³ - 2 / x with x, which is the
/// semi-major axis. `choices` has these two at its end and then the number of points; `x` has an error of the position (m) at its end.
/// # Safety
/// `choices` must point to 6 numbers for each, `x` to 14 and `out` to 43.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_orbit_differences(n: usize, choices: *const [i32; 6], x: *const [f64; 14], out: *mut [f64; 43]) {
    let (choices, x, out) = unsafe { (slice::from_raw_parts(choices, n), slice::from_raw_parts(x, n), slice::from_raw_parts_mut(out, n)) };
    for ((&[set, angle, kept, other, by, points], x), out) in choices.iter().zip(x).zip(out) {
        let part = |i: usize| std::array::from_fn(|k| x[i + k]);
        out.fill(f64::NAN);
        let (Some(from), Some(to), Some(&kept)) = (Variables::from_ids(set, angle), Variables::from_ids(other, by), KINDS.get(kept as usize)) else { continue };
        let Some(orbit) = Orbit::with_rates_as(from, part(0), part(6), kept, x[12]) else { continue };
        let a = orbit.semi_major_axis();
        let rows = orbit.differences(to, points as usize, x[13], |o| { o.acceleration()?; let (p, v) = (o.position, o.velocity); Some([p.x, p.y, p.z, v.x, v.y, v.z, o.semi_major_axis()]) });
        if let Some(rows) = rows { out[..42].copy_from_slice(rows.as_flattened()); }
        if let Some([slope]) = (Differences { points: points as usize, step: x[13] }).slopes(a, |x| Some([x * x * x - 2.0 / x])) { out[42] = slope; }
    }
}

/// Orbits at `n` dates between two others that go on by themselves. Given for each: what the dates of both and the date asked for are shifted by, then position and velocity of both. `step` is the order of the step or -1
/// for a quadratic one. `kind` is -1 for plain numbers without derivatives.
/// # Safety
/// `dates` must point to 3 dates for each, `x` to 15 numbers of the kind and `out` to 27, or 9 plain ones.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_blended_orbits(kind: i32, n: usize, mu: f64, dates: *const [[i64; 2]; 3], steps: *const i32, x: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(bare: bool, n: usize, mu: f64, dates: *const [[i64; 2]; 3], steps: *const i32, x: *const f64, out: *mut f64) {
        let results = if bare { 9 } else { ORBIT * T::SIZE };
        let (dates, steps, x) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(steps, n), slice::from_raw_parts(x, n * 15 * T::SIZE)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let step = if steps[i] < 0 { SmoothStep::Quadratic } else { SmoothStep::Order(steps[i] as usize) };
            let dates = dates[i].map(|[seconds, attos]| Epoch(TimeOffset { seconds, attos }));
            let (mut x, mut r) = (Numbers(&x[i * 15 * T::SIZE..]), Results(out));
            let shifts: [T; 3] = x.some();
            let places = [0, 1].map(|_| FieldPlace::new(x.vector::<T>(), x.vector()));
            if bare {
                let [from, to, at] = std::array::from_fn(|k| dates[k].shifted(shifts[k].value()));
                let orbit = |p: &FieldPlace<T>| Orbit::from_motion(Variables::Cartesian, p.position.plain(), p.velocity.plain(), crate::math::Vector3::ZERO, mu);
                let found = orbit(&places[0]).zip(orbit(&places[1])).and_then(|(a, b)| blend([(from, &a), (to, &b)], at, step, |o, from| o.shifted(at.since(from))));
                match found.and_then(|o| Some([o.position, o.velocity, o.acceleration()?])) { Some(all) => for v in all { r.all([v.x, v.y, v.z]); }, None => r.nothing::<f64>(9) }
            } else {
                let [from, to, at] = std::array::from_fn(|k| FieldEpoch::from(dates[k]).shifted_by(shifts[k]));
                let orbit = |p: &FieldPlace<T>, at| FieldOrbit::from_place(Variables::Cartesian, *p, at, T::from(mu));
                let found = orbit(&places[0], from).zip(orbit(&places[1], to)).and_then(|(a, b)| field_blend([&a, &b], &at, step, |o| {
                    let tree = FieldTree::new(tree());
                    let state = Analytical::kepler(&tree, o.clone(), Tree::GCRF).ok()?.propagate(&at).ok()?;
                    state.orbit().cloned()
                }));
                describe(found, dates[2], &mut r);
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind.max(0), all(kind < 0, n, mu, dates, steps, x, out)) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unknown_numbers_of_kinds_have_no_results() {
        assert_eq!([orekit_rs_field_orbit_count(99), orekit_rs_field_orbit_count(-1), crate::ffi::field_samples::orekit_rs_field_sample_count(999)], [0; 3]);
        let x = [7e6, 0.01, 0.2, 0.3, 0.4, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.986e14];
        for (choices, known) in [([1, 0, 0], true), ([99, 0, 0], false), ([1, 0, 99], false), ([1, -5, 0], false)] {
            let mut out = [1.0; PLAIN];
            unsafe { orekit_rs_orbit_elements(1, &choices, &x, out.as_mut_ptr()) };
            assert_eq!(out[0].is_nan(), !known, "{choices:?}");
            assert!(known || out.iter().all(|x| x.is_nan()));
        }
    }
}
