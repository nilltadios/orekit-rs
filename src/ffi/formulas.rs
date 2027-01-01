//! Bodies that turn by formulas, for the Java side. The formulas here are samples, which have what a user may write: exponentials, roots, products, steps at a date.
use super::bodies::center;
use super::fields::{for_kind, Results, Row};
use crate::bodies::{Ephemeris, Formula, Turning};
use crate::coordinates::{FieldRotation, FieldTurn, Triple};
use crate::math::gradient::Gradient;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::Vector3;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Which formula there is for the pole, the node and the prime meridian, and their numbers.
#[derive(Clone, Copy)]
#[repr(C)]
pub struct Sample { pole: i32, node: i32, meridian: i32, unused: i32, numbers: [f64; 16] }

const CENTURY: f64 = 36525.0 * 86400.0;

impl Sample {
    fn time<T: Scalar>(&self, date: &FieldEpoch<T>) -> T { date.since_epoch(Epoch::J2000) / CENTURY }
    /// An angle that grows evenly, with a wave.
    fn angle<T: Scalar>(&self, t: T, k: usize) -> T {
        let p = &self.numbers[k..];
        t * p[1] + p[0] + Scalar::sin(t * p[2]) * p[3]
    }
    fn direction<T: Scalar>(alpha: T, delta: T) -> Triple<T> {
        let ((sa, ca), (sd, cd)) = (alpha.sin_cos(), delta.sin_cos());
        Triple([ca * cd, sa * cd, sd])
    }
    /// Whether a date comes before the one at which some formulas change.
    fn early<T: Scalar>(&self, t: T) -> bool { t.value() < self.numbers[8] }
}

impl Turning for Sample {
    fn pole<T: Scalar>(&self, date: &FieldEpoch<T>) -> Triple<T> {
        let (t, p) = (self.time(date), &self.numbers);
        let (a, d) = (self.angle(t, 0), self.angle(t, 4));
        match self.pole {
            0 => Self::direction(a, d),
            1 => {
                let (x, y) = ((-(t * t)).exp() * p[1], (t * t + 1.0).sqrt() * p[5]);
                Triple([x, y, x.hypot(y) + p[4]])
            }
            2 => if self.early(t) { Self::direction(a, d) } else { Self::direction(d, a) },
            _ => Triple([T::ZERO, T::ZERO, a]),
        }
    }
    fn node<T: Scalar>(&self, date: &FieldEpoch<T>) -> Triple<T> {
        let t = self.time(date);
        let usual = || Triple::fixed(Vector3::PLUS_K).cross(self.pole(date));
        match self.node {
            0 => usual(),
            1 => Triple([T::ZERO; 3]),
            2 => { let (s, c) = self.angle(t, 0).sin_cos(); Triple([-s, c, t * self.numbers[9]]) }
            3 => self.pole(date).times(self.numbers[10]),
            5 => Triple([T::ZERO + f64::NAN; 3]),
            // so short that Orekit takes it for zero
            _ => usual().times(1e-160),
        }
    }
    fn meridian<T: Scalar>(&self, date: &FieldEpoch<T>) -> T {
        let (t, p) = (self.time(date), &self.numbers);
        let even = t * p[12] + p[11];
        match self.meridian {
            0 => even,
            1 => { let (s, c) = even.sin_cos(); s.atan2(c * p[13]) }
            2 => ((t * p[14]).exp() + 1.0).sqrt() * p[15] + even,
            _ => if self.early(t) { even } else { even * 2.0 + p[13] },
        }
    }
}

/// Turns a body by a formula. Returns -1 for an unknown body.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_set_formula(ephemeris: &mut Ephemeris, body: i32, sample: &Sample) -> i32 {
    let Some(body) = center(body) else { return -1 };
    ephemeris.set_formula(body, Formula::new(*sample).with::<Gradient<0>>().with::<Gradient<1>>().with::<Gradient<6>>().with::<Gradient<20>>()
        .with::<Derivative1>().with::<Derivative2>().with::<Derivative1<Gradient<6>>>().with::<Derivative2<Gradient<6>>>());
    0
}

/// Pole, node and prime meridian; the rotation of the equator, the same turn with its rate, with its acceleration, and after a change without any turn; and the turn of the body from there.
const RESULTS: usize = 7 + 4 + 7 + 10 + 10 + 10;

/// How many numbers [`orekit_rs_field_formula`] gives for each date.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_formula_count() -> usize { RESULTS }

/// How a body with a formula turns at `n` dates that are shifted by numbers with derivatives. Returns -1 if it has no formula.
/// # Safety
/// `dates` and `shifts` must have `n` items, `out` as many numbers for each as [`orekit_rs_field_formula_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_formula(kind: i32, ephemeris: &Ephemeris, body: i32, n: usize, dates: *const Epoch, shifts: *const f64, out: *mut f64) -> i32 {
    unsafe fn all<T: Row>(ephemeris: &Ephemeris, body: i32, n: usize, dates: *const Epoch, shifts: *const f64, out: *mut f64) -> i32 {
        let Some(turns) = center(body).and_then(|c| ephemeris.formula_of(c)) else { return -1 };
        let (dates, shifts) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(shifts, n * T::SIZE)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * RESULTS * T::SIZE) }.chunks_exact_mut(RESULTS * T::SIZE).enumerate() {
            let date = FieldEpoch::from(dates[i]).shifted_by(T::read(&shifts[i * T::SIZE..]));
            let mut r = Results(out);
            for v in turns.vectors(&date) { r.vector(v); }
            r.put(turns.meridian(&date));
            match turns.equator(&date) { Ok(q) => r.all(q.0), Err(_) => r.nothing::<T>(4) }
            match turns.moving_equator(&date) { Ok(FieldTurn { rotation, rate, .. }) => { r.all(rotation.0); r.vector(rate); } Err(_) => r.nothing::<T>(7) }
            match turns.full_equator(&date) {
                Ok(turn) => { r.turn(turn); r.turn(turn.after(FieldTurn::still(FieldRotation::IDENTITY))); }
                Err(_) => r.nothing::<T>(20),
            }
            r.turn(turns.fixed(&date));
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(ephemeris, body, n, dates, shifts, out)) }
}
