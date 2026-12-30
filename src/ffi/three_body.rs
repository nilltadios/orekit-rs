//! The circular restricted three-body problem for the C interface. A status is 0 for success, 1 if the motion could not be followed, 2 if it does not
//! cross the plane y = 0, 3 if the equations are singular, 4 if there are not enough variables.
use super::bodies::{center, flat, frame, FrameOf};
use crate::bodies::{Ephemeris, Moment};
use crate::math::eigen::{decompose, Complex, Eigen, EPSILON};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::propagation::{Failure, Steps};
use crate::three_body::{earth_moon_distance, jupiter_distance, potential, propagate, Error, Kind, Near, Orbit, Patch, Richardson, Shooting, System, WithTransition, MOON_DISTANCE};
use crate::time::Epoch;
use super::slice;

pub(super) fn status(result: Result<(), Error>) -> i32 {
    match result { Ok(()) => 0, Err(Error::Lost(_)) => 1, Err(Error::NoCrossing) => 2, Err(Error::Singular) => 3, Err(Error::Unsolvable) => 4 }
}

/// Smallest and largest step, seven absolute and seven relative tolerances.
type Limits = [f64; 16];

fn steps(l: &Limits) -> Steps<7> { Steps { min: l[0], max: l[1], absolute: std::array::from_fn(|i| l[2 + i]), relative: std::array::from_fn(|i| l[9 + i]) } }

/// Usual distance (m) in a year: of Earth and Moon (0), of the Sun from both of them (1), of Jupiter from the Sun (2).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_three_body_distance(pair: i32, year: i32) -> f64 {
    match pair { 0 => MOON_DISTANCE, 1 => earth_moon_distance(year), 2 => jupiter_distance(year), _ => f64::NAN }
}

/// Describes two bodies, `gm` being the gravitational coefficient of the larger one. Returns -1 if there are no Lagrange points.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_three_body_system(gm: f64, mu: f64, distance: f64, out: &mut System) -> i32 {
    match System::new(gm, mu, distance) { Some(system) => { *out = system; 0 } None => -1 }
}

/// The potential at `n` positions, then its derivatives by x, y, z, xx, xy, yy, xz, yz, zz.
/// # Safety
/// `positions` must point to `3n` doubles and `out` to `10n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_three_body_potential(mu: f64, n: usize, positions: *const Vector3, out: *mut [f64; 10]) {
    for (&p, o) in unsafe { slice::from_raw_parts(positions, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        let u = potential(mu, p);
        o[0] = u.value;
        o[1..4].copy_from_slice(&u.slope);
        o[4..].copy_from_slice(&u.curvature);
    }
}

/// Position, velocity and acceleration in a frame for `n` positions and velocities in the units of the problem. Returns -1 for an unknown body or frame.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `6n` doubles and `out` to `9n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_three_body_real(system: &System, ephemeris: &Ephemeris, larger: i32, smaller: i32, within: &FrameOf, n: usize, epochs: *const Epoch,
        states: *const [Vector3; 2], out: *mut [f64; 9]) -> i32 {
    let (Some(larger), Some(smaller), Some(frame)) = (center(larger), center(smaller), frame(ephemeris, *within)) else { return -1 };
    let (e, s, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    for ((&e, &s), o) in e.iter().zip(s).zip(o) { *o = flat(system.to_real(ephemeris, [larger, smaller], s, Moment::new(e), frame)); }
    0
}

/// Position, velocity and period by Richardson's series around L1 (`point` 0) or L2 (1): a northern (`kind` 0) or southern (1) halo orbit or one in the plane (2)
/// of a `size` in meters, at a time and phase. Returns -1 for another point.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_three_body_guess(system: &System, point: i32, kind: i32, size: f64, time: f64, phase: f64, out: &mut Orbit) -> i32 {
    let near = match point { 0 => Near::L1, 1 => Near::L2, _ => return -1 };
    let series = Richardson::new(system, near);
    let ([position, velocity], period) = match kind {
        0 | 1 => (series.halo(size, kind == 0, time, phase), series.halo_period(size)),
        _ => (series.lyapunov(size, time, phase), series.lyapunov_period(size)),
    };
    *out = Orbit { position, velocity, period };
    0
}

/// Corrects a halo orbit, or one in the plane if `planar` is not zero, which stays as it is without success. Returns a status.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_three_body_correct(system: &System, planar: i32, orbit: &mut Orbit) -> i32 {
    let kind = if planar == 0 { Kind::Halo } else { Kind::Lyapunov };
    status(orbit.corrected(system, kind).map(|o| *orbit = o))
}

/// Position and velocity a small step along the stable or unstable manifold. Returns -1 if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_three_body_manifold(system: &System, state: &WithTransition, stable: i32, out: &mut [Vector3; 2]) -> i32 {
    match Orbit::manifold(system, state, stable != 0) { Some(to) => { *out = to; 0 } None => -1 }
}

/// Eigenvalues of a matrix given by rows, then its eigenvectors, each number as its real and imaginary part. Returns -1 if there are none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_eigen(matrix: &Matrix6, out: &mut [Complex; 42]) -> i32 {
    let Some(Eigen { values, vectors }) = decompose(matrix, EPSILON) else { return -1 };
    out[..6].copy_from_slice(&values);
    out[6..].copy_from_slice(vectors.as_flattened());
    0
}

/// Where a motion ends.
#[repr(C)]
pub struct End { time: f64, state: WithTransition, slope: WithTransition }

/// Follows a state, with derivatives unless `partials` is zero, for a time; `stop` ends it at the plane y = 0. `out` gets the state at each of `n` times that is reached.
/// Returns a status.
/// # Safety
/// `times` must point to `n` doubles and `out` to `43n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_three_body_propagate(mu: f64, limits: &Limits, partials: i32, stop: i32, state: &WithTransition, time: f64, n: usize, times: *const f64,
        out: *mut WithTransition, end: &mut End) -> i32 {
    let (times, out) = unsafe { (slice::from_raw_parts(times, n), slice::from_raw_parts_mut(out, n)) };
    let mut run = || -> Result<(), Failure> {
        if partials != 0 {
            let last = propagate(mu, state, time, stop != 0, &steps(limits), times, |i, y| out[i] = *y)?;
            *end = End { time: last.t, state: last.y, slope: last.slope };
        } else {
            let mut start = [0.0; 7];
            start.copy_from_slice(&state[..7]);
            let last = propagate(mu, &start, time, stop != 0, &steps(limits), times, |i, y| out[i][..7].copy_from_slice(y))?;
            end.time = last.t;
            end.state[..7].copy_from_slice(&last.y);
            end.slope[..7].copy_from_slice(&last.slope);
        }
        Ok(())
    };
    status(run().map_err(Error::Lost))
}

/// A constraint for a component of a patch.
#[repr(C)]
pub struct Constraint { pub(super) patch: i64, pub(super) component: i64, pub(super) value: f64 }

impl Constraint {
    /// Whether there are such a patch, among one more than there are arcs, and such a component from `first` on.
    pub(super) fn fits(&self, arcs: usize, first: i64) -> bool { (0..=arcs as i64).contains(&self.patch) && (first..6).contains(&self.component) }
}

/// Moves `n` patches until the arcs between them join. `limits` has steps for each of the `n - 1` arcs; `fixed` constraints keep a component as it is, the
/// others ask for a value. Returns a status, or -1 for a component that does not exist.
/// # Safety
/// The pointers must point to as many items as the number before them says, `limits` to `n - 1`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_three_body_shoot(mu: f64, closed: i32, tolerance: f64, iterations: i32, fixed_count: usize, fixed: *const Constraint, wanted_count: usize,
        wanted: *const Constraint, n: usize, patches: *mut Patch, limits: *const Limits) -> i32 {
    if n < 2 { return -1; }
    let (fixed, wanted) = unsafe { (slice::from_raw_parts(fixed, fixed_count), slice::from_raw_parts(wanted, wanted_count)) };
    let (patches, limits) = unsafe { (slice::from_raw_parts_mut(patches, n), slice::from_raw_parts(limits, n - 1)) };
    if fixed.iter().chain(wanted).any(|c| !c.fits(n - 1, 0)) { return -1; }
    let fixed: Vec<_> = fixed.iter().map(|c| (c.patch as usize, c.component as usize)).collect();
    let wanted: Vec<_> = wanted.iter().map(|c| (c.patch as usize, c.component as usize, c.value)).collect();
    let steps: Vec<_> = limits.iter().map(steps).collect();
    status(Shooting { mu, steps: &steps, fixed: &fixed, wanted: &wanted, closed: closed != 0, tolerance, iterations: iterations.max(0) as u32 }.correct(patches))
}
