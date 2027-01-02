//! Satellites from Intelsat's eleven elements with derivatives, for the Java side.
use super::field_orbits::{describe, ORBIT};
use super::fields::{for_kind, Numbers, Results, Row};
use crate::analytical::intelsat::field::FieldElements;
use crate::coordinates::FieldPlace;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// The elements, what the dates are shifted by, and a change of frame: a place that is added, a turn, and 1 if both frames are the same, so that nothing changes.
const GIVEN: usize = 11 + 2 + 9 + 10 + 1;
const RESULTS: usize = 9 + 9 + ORBIT + 1;

/// How many numbers [`orekit_rs_field_intelsat`] takes (0) and gives (1) for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_intelsat_count(what: i32) -> usize { [GIVEN, RESULTS].get(what as usize).copied().unwrap_or(0) }

/// Earth-fixed motion, longitude, latitude and distance with their derivatives by time, and the orbit in another frame with its central attraction, for `n` items with the date of the elements and the wanted one.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_intelsat_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_intelsat(kind: i32, n: usize, x: *const f64, dates: *const [Epoch; 2], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, dates: *const [Epoch; 2], out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let (x, dates) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut x, mut r) = (Numbers(&x[i * given..][..given]), Results(out));
            let (mean, waves): ([T; 3], [[T; 2]; 4]) = (x.some(), std::array::from_fn(|_| x.some()));
            let [epoch, date] = dates[i].map(|date| FieldEpoch::from(date).shifted_by(x.next::<T>()));
            let (origin, turn, same) = (x.place::<T>(), x.turn::<T>(), x.next::<T>().value() == 1.0);
            let elements = FieldElements { epoch, mean, longitude: [waves[0], waves[1]], latitude: [waves[2], waves[3]] };
            let there = elements.at(&date);
            r.place(there.place);
            r.all(there.polar.into_iter().flatten());
            let seen = |p: FieldPlace<T>| turn.apply(FieldPlace { position: p.position + origin.position, velocity: p.velocity + origin.velocity, acceleration: p.acceleration + origin.acceleration });
            let orbit = elements.orbit(&date, |p| Some(if same { p } else { seen(p) }));
            let mu = orbit.as_ref().map(|orbit| orbit.mu);
            describe(orbit, dates[i][1], &mut r);
            match mu { Some(mu) => r.put(mu), None => r.nothing::<T>(1) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, dates, out)) }
}
