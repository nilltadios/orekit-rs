//! Moving frames, ways over the Earth, trends of values over time, and normalization of gravity fields.
use crate::attitude::State;
use crate::ccsds::Motion;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::Vector3;
use crate::propagation::normalization;
use crate::time::Epoch;
use crate::trend::{Observed, Trend};
use crate::waypoints::{Way, Waypoints};
use std::slice;

fn state(v: &[f64]) -> State { State { position: Vector3::new(v[0], v[1], v[2]), velocity: Vector3::new(v[3], v[4], v[5]), acceleration: Vector3::new(v[6], v[7], v[8]) } }

/// What is done with frames that turn, by `what`. A motion is given by 10 numbers (quaternion, rate, acceleration), a state or a vector with its derivatives by 9:
/// 0 the motion `a` after `t` seconds, 1 `a` after `b`, 2 `a` without `b` before it, 3 the reverse of `a`, 4 the motion that takes the vector `a` to the
/// vector `b`, 5 the one that takes the two vectors `a` to the two vectors `b` with the tolerance `t`, 6 the state `b` seen from `a`, 7 the modified
/// Rodrigues vector of `a` with the sign `t` and its derivatives, 8 the motion for such a vector `a`, 9 the constant rate that leads from `a` to `b` in `t` seconds.
/// Returns 1 if there is no result.
/// # Safety
/// `a`, `b` and `out` must point to as many numbers as that needs.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_motion(what: i32, a: *const f64, b: *const f64, t: f64, out: *mut f64) -> i32 {
    let read = |p: *const f64, n: usize| unsafe { slice::from_raw_parts(p, n) };
    let motion = |p| Motion::from_slice(read(p, 10));
    let both = |p| { let v = read(p, 18); [state(v), state(&v[9..])] };
    let flat = |r: [[f64; 3]; 3]| r.concat();
    let result = match what {
        0 => motion(a).shifted(t).to_array().to_vec(),
        1 => motion(a).after(motion(b)).to_array().to_vec(),
        2 => motion(a).after(motion(b).revert()).to_array().to_vec(),
        3 => motion(a).revert().to_array().to_vec(),
        4 => { let Some(m) = Motion::turning(state(read(a, 9)), state(read(b, 9))) else { return 1 }; m.to_array().to_vec() }
        5 => { let Some(m) = Motion::aligning(both(a), both(b), t).filter(|m| !m.rotation.q0.is_nan()) else { return 1 }; m.to_array().to_vec() }
        6 => { let s = motion(a).apply(state(read(b, 9))); flat([s.position, s.velocity, s.acceleration].map(|v| [v.x, v.y, v.z])) }
        7 => flat(motion(a).modified_rodrigues(t)),
        8 => { let v = read(a, 9); Motion::from_modified_rodrigues(std::array::from_fn(|i| std::array::from_fn(|j| v[3 * i + j]))).to_array().to_vec() }
        _ => { let r = Motion::rate_between(motion(a).rotation, motion(b).rotation, t); vec![r.x, r.y, r.z] }
    };
    unsafe { slice::from_raw_parts_mut(out, result.len()) }.copy_from_slice(&result);
    0
}

/// Earth-fixed positions and velocities at `m` dates on a way through `n` points (latitude, longitude, altitude): straight (0), along rhumb lines (1) or along
/// great circles (2). Bit 0 of `waits` lets it stand still before the first point and bit 1 after the last one. Not numbers where there is no position. Returns 1 if there is no way.
/// # Safety
/// `dates` and `points` must point to `n` items, `at` and `out` to `m`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_waypoints(radius: f64, flattening: f64, way: i32, waits: i32, n: usize, dates: *const Epoch, points: *const Geodetic, m: usize, at: *const Epoch, out: *mut [Vector3; 2]) -> i32 {
    let way = match way { 0 => Way::Straight, 1 => Way::Loxodrome, _ => Way::GreatCircle };
    let (dates, points) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(points, n)) };
    let points: Vec<_> = dates.iter().copied().zip(points.iter().map(|p| Geodetic::normalized(p.latitude, p.longitude, p.altitude))).collect();
    let Some(way) = Waypoints::new(Ellipsoid { radius, flattening }, way, &points, waits & 1 != 0, waits & 2 != 0) else { return 1 };
    let nothing = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
    for (date, o) in unsafe { slice::from_raw_parts(at, m).iter().zip(slice::from_raw_parts_mut(out, m)) } { *o = way.at(*date).unwrap_or([nothing; 2]); }
    0
}

/// A polynomial of a degree and oscillations, with their coefficients.
#[repr(C)]
pub struct TrendIn { degree: usize, harmonics: usize, rates: *const f64, coefficients: *mut f64, reference: Epoch }

impl TrendIn {
    unsafe fn read(&self) -> Trend {
        let Self { degree, harmonics, reference, .. } = *self;
        let (rates, coefficients) = unsafe { (slice::from_raw_parts(self.rates, harmonics), slice::from_raw_parts(self.coefficients, degree + 1 + 2 * harmonics)) };
        Trend { degree, rates: rates.to_vec(), reference, coefficients: coefficients.to_vec() }
    }
}

/// Fits the coefficients to `n` values. Returns 1, and changes nothing, if that is not possible.
/// # Safety
/// The pointers in `trend` must point to as many numbers as it says, and `observed` to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_trend_fit(trend: &TrendIn, n: usize, observed: *const Observed, rms: f64, max_iterations: usize) -> i32 {
    let mut t = unsafe { trend.read() };
    if t.fit(unsafe { slice::from_raw_parts(observed, n) }, rms, max_iterations).is_err() { return 1; }
    unsafe { slice::from_raw_parts_mut(trend.coefficients, t.coefficients.len()) }.copy_from_slice(&t.coefficients);
    0
}

/// Values and their first two derivatives at `n` dates, of the powers up to `degree` and the first `harmonics` oscillations. Returns the sum of all amplitudes.
/// # Safety
/// As before; `dates` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_trend_values(trend: &TrendIn, degree: usize, harmonics: usize, n: usize, dates: *const Epoch, out: *mut [f64; 3]) -> f64 {
    let t = unsafe { trend.read() };
    for (d, o) in unsafe { slice::from_raw_parts(dates, n).iter().zip(slice::from_raw_parts_mut(out, n)) } { *o = t.at(*d, degree, harmonics); }
    t.amplitude()
}

/// The coefficients of one polynomial of degree `combined` of the seconds since the first of `dates`, for the same part of a trend from the second to the third one. Returns 1 if there is none.
/// # Safety
/// As before; `dates` must point to three dates and `out` to `combined + 1` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_trend_polynomial(trend: &TrendIn, combined: usize, degree: usize, harmonics: usize, dates: &[Epoch; 3], step: f64, out: *mut f64) -> i32 {
    let Ok(p) = unsafe { trend.read() }.as_polynomial(combined, dates[0], degree, harmonics, dates[1], dates[2], step) else { return 1 };
    unsafe { slice::from_raw_parts_mut(out, combined + 1) }.copy_from_slice(&p);
    0
}

/// Turns coefficients (C, S), by degree and then order up to the smaller of the degree and `order`, into plain ones, or into normalized ones if `normalize` is not 0. Returns 1 if the factors are too small.
/// # Safety
/// `cs` must point to that many pairs.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_normalization(degree: usize, order: usize, normalize: i32, cs: *mut [f64; 2]) -> i32 {
    let Some(factors) = normalization::factors(degree, order) else { return 1 };
    let factors = factors.concat();
    for (cs, f) in unsafe { slice::from_raw_parts_mut(cs, factors.len()) }.iter_mut().zip(factors) { *cs = cs.map(|c| if normalize != 0 { c / f } else { c * f }); }
    0
}
