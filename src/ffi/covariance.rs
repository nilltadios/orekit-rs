//! Covariances of the state.
use super::frames::text;
use crate::covariance::{convert, propagate, Place, Representation};
use crate::lof::Lof;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::propagation::Variables;
use std::slice;

/// Variables (0 Cartesian, 1 Keplerian, 2 circular, 3 equinoctial), kind of angle, and the length of the name of a local
/// orbital frame as in Orekit's `LOFType`, or zero.
#[repr(C)]
pub struct Kind { set: i32, angle: i32, length: i64, name: *const u8 }

/// # Safety
/// `name` must point to `length` bytes.
pub(super) unsafe fn representation(k: &Kind) -> Option<Representation> {
    if k.length == 0 { return Variables::from_ids(k.set, k.angle).map(Representation::Inertial); }
    Lof::from_name(&unsafe { text(k.name, usize::try_from(k.length).ok()?) }).map(Representation::Local)
}

/// Propagates `n` covariances with the matrices `transitions`, unless that is null, then converts them, in place. `places`
/// holds the position, velocity and acceleration of each satellite after propagation; a zero acceleration stands for the
/// attraction of the central body. Returns how many could not be converted, which become NaN, or -1 for an unknown name.
/// # Safety
/// `transitions` and `covariances` must point to `36n` doubles, rows first, and `places` to `9n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_covariances(n: usize, places: *const [Vector3; 3], mu: f64, from: &Kind, to: &Kind, transitions: *const Matrix6, covariances: *mut Matrix6) -> i64 {
    let (Some(from), Some(to)) = (unsafe { representation(from) }, unsafe { representation(to) }) else { return -1 };
    let (places, all) = unsafe { (slice::from_raw_parts(places, n), slice::from_raw_parts_mut(covariances, n)) };
    if !transitions.is_null() {
        for (c, t) in all.iter_mut().zip(unsafe { slice::from_raw_parts(transitions, n) }) { *c = propagate(c, t); }
    }
    let mut failed = 0;
    for (c, &[position, velocity, acceleration]) in all.iter_mut().zip(places) {
        *c = convert(c, &Place { position, velocity, acceleration }, mu, from, to).unwrap_or_else(|| { failed += 1; [[f64::NAN; 6]; 6] });
    }
    failed
}
