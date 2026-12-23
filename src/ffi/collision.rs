//! Probabilities of collision.
use super::covariance::{representation, Kind};
use crate::collision::{Encounter, Method, Plane, Satellite};
use crate::covariance::Place;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use std::slice;

/// Position, velocity and acceleration of both satellites, their covariances by rows, and the sum of their radii.
#[repr(C)]
pub struct Pair { places: [[Vector3; 3]; 2], covariances: [Matrix6; 2], radius: f64 }

/// For each of `n` pairs: position of the second satellite in the plane of the collision (0 default, 1 Valsecchi) and standard
/// deviations, along the principal axes; then value, lower and upper limit of the probability by the six methods in the order of
/// [`Method`]. Not numbers where there is no result. Returns -1 for an unknown name of a local orbital frame.
/// # Safety
/// `pairs` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_collisions(mu: f64, plane: i32, first: &Kind, second: &Kind, n: usize, pairs: *const Pair, out: *mut [f64; 22]) -> i32 {
    let (Some(first), Some(second)) = (unsafe { representation(first) }, unsafe { representation(second) }) else { return -1 };
    let plane = if plane == 0 { Plane::Default } else { Plane::Valsecchi };
    for (pair, out) in unsafe { slice::from_raw_parts(pairs, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        out.fill(f64::NAN);
        let satellite = |i: usize, about| {
            let [position, velocity, acceleration] = pair.places[i];
            Satellite { place: Place { position, velocity, acceleration }, covariance: &pair.covariances[i], about }
        };
        let Some(e) = Encounter::new(mu, [satellite(0, first), satellite(1, second)], pair.radius, plane) else { continue };
        out[..4].copy_from_slice(&[e.x, e.y, e.sigma_x, e.sigma_y]);
        for (method, out) in [Method::Alfano2005, Method::Alfriend1999, Method::Alfriend1999Max, Method::Chan1997, Method::Laas2015, Method::Patera2005].into_iter().zip(out[4..].chunks_mut(3)) {
            if let Some(p) = e.probability(method) { out.copy_from_slice(&[p.value, p.lower, p.upper]); }
        }
    }
    0
}
