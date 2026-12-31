//! Lambert's problem with all settings, and how its solutions change with the boundaries.
use crate::lambert::{jacobian, Lambert, Path, Refused, Search, Shape};
use crate::math::Vector3;
use super::slice;

/// Two positions (m), the time of flight (s) and how to look for solutions.
#[repr(C)]
pub struct LambertIn {
    mu: f64, positions: [Vector3; 2], time: f64, absolute: f64, relative: f64, most: u32,
    /// Not 0 for orbits whose angular momentum has a positive z component.
    posigrade: i32,
    /// Full revolutions that are wanted, negative for all.
    revolutions: i64,
}

/// Velocities at both ends (m/s), full revolutions, path (0 low, 1 high, 2 with the least energy) and orbit (0 ellipse, 1 parabola, 2 hyperbola).
#[repr(C)]
pub struct LambertOut { velocities: [Vector3; 2], revolutions: i32, path: i32, shape: i32, unused: i32 }

/// The solutions of one problem, of which `room` are written. Returns their number, -1 if there are none because a search fails or the positions are aligned with the
/// centre, and -2 - n if at most n revolutions are possible and more were wanted.
/// # Safety
/// `out` must have room for `room` solutions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_lambert_solutions(problem: &LambertIn, room: usize, out: *mut LambertOut) -> i64 {
    let &LambertIn { mu, positions, time, absolute, relative, most, posigrade, revolutions } = problem;
    let Some(l) = Lambert::searching(Search { most, absolute, relative }, mu, posigrade != 0, positions, time) else { return -1 };
    match l.solutions(u32::try_from(revolutions).ok()) {
        Err(Refused::NotConverged) => -1,
        Err(Refused::TooManyRevolutions { most }) => -2 - most as i64,
        Ok(all) => {
            let shape = match l.shape() { Shape::Ellipse => 0, Shape::Parabola => 1, Shape::Hyperbola => 2 };
            for (o, t) in unsafe { slice::from_raw_parts_mut(out, room) }.iter_mut().zip(&all) {
                let path = match t.path { Path::Low => 0, Path::High => 1, Path::MinimumEnergy => 2 };
                *o = LambertOut { velocities: [t.start, t.end], revolutions: t.revolutions as i32, path, shape, unused: 0 };
            }
            all.len() as i64
        }
    }
}

/// The derivatives of the velocities at both ends by the dates and positions there, by rows; see [`jacobian`]. Returns 1 if there are none.
/// # Safety
/// `start` must point to a position and a velocity, and `out` to 48 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_lambert_jacobian(mu: f64, start: &[Vector3; 2], time: f64, out: &mut [[f64; 8]; 6]) -> i32 {
    jacobian(mu, start[0], start[1], time).map_or(1, |j| { *out = j; 0 })
}
