//! Impulses with derivatives, for the Java side.
use super::field_frames::epoch;
use super::field_orbits::{describe, ORBIT};
use super::fields::{for_kind, Numbers, Results, Row};
use crate::control::{FieldAim, FieldImpulse};
use crate::coordinates::FieldRotation;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::{Cost, Variables};
use crate::time::FieldEpoch;
use super::slice;

/// Numbers of each item: elements and their rates, the attraction, the shift of the date, mass, specific impulse, a rotation, and the change of velocity or the largest size and the wanted
/// semi-major axis.
const GIVEN: usize = 6 + 6 + 4 + 4 + 3;
/// The change of velocity, the mass and the orbit.
const RESULTS: usize = 3 + 1 + ORBIT;
/// The set of elements, the kind of angle, whether the rates count, the aim (0 fixed, 1 semi-major axis, 2 circular), the cost, and whether time runs forward.
const CHOICES: usize = 6;

/// How many numbers [`orekit_rs_field_aims`] takes (0) and gives (1) for each item, and how many choices it takes (2).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_aim_count(what: i32) -> usize { [GIVEN, RESULTS, CHOICES].get(what as usize).copied().unwrap_or(0) }

fn aims<T: Row>(x: &mut Numbers, date: [i64; 2], [set, angle, rated, aim, cost, forward]: [i32; CHOICES], r: &mut Results) {
    let (values, rates): ([T; 6], [T; 6]) = (x.some(), x.some());
    let [mu, shift, mass, isp] = x.some();
    let rotation = FieldRotation(x.some());
    let vector = x.vector::<T>();
    let (date, forward) = (epoch(date), forward != 0);
    let (Some(variables), Some(&cost)) = (Variables::from_ids(set, angle), Cost::ALL.get(cost as usize)) else { return r.unknown() };
    let elements = FieldElements { variables, values };
    let at = FieldEpoch::from(date).shifted_by(shift);
    let Some(orbit) = (if rated != 0 { FieldOrbit::with_rates(elements, rates, at, mu) } else { FieldOrbit::new(elements, at, mu) }) else { return r.nothing::<T>(RESULTS) };
    let [most, wanted, _] = vector.0;
    let aim = match aim { 0 => FieldAim::Fixed(vector), 1 => FieldAim::SemiMajorAxis { most, wanted }, _ => FieldAim::Circular { most } };
    match aim.at(&orbit, forward) { Some(v) => r.vector(v), None => r.nothing::<T>(3) }
    let after = FieldImpulse { aim, isp, cost }.applied(&orbit, mass, rotation, forward);
    match after { Some((_, mass)) => r.put(mass), None => r.nothing::<T>(1) }
    describe(after.map(|(orbit, _)| orbit), date, r);
}

/// What `n` impulses are and lead to.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_aim_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_aims(kind: i32, n: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [i64; 2], choices: *const [i32; CHOICES], out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let (x, dates, choices) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            aims::<T>(&mut Numbers(&x[i * given..][..given]), dates[i], choices[i], &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, dates, choices, out)) }
}
