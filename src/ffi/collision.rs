//! Probabilities of collision.
use super::covariance::{representation, Kind};
use super::errors::keep;
use super::Context;
use crate::ccsds::File;
use crate::collision::{trapezoid, Conjunction, Encounter, Method, Passage, Plane, Satellite};
use crate::covariance::{Place, Representation};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use super::slice;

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
    let plane = side(plane);
    for (pair, out) in unsafe { slice::from_raw_parts(pairs, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        out.fill(f64::NAN);
        let Ok(e) = Encounter::new(mu, pair.satellites([first, second]), pair.radius, plane) else { continue };
        out[..4].copy_from_slice(&[e.x, e.y, e.sigma_x, e.sigma_y]);
        for (method, out) in [Method::Alfano2005, Method::Alfriend1999, Method::Alfriend1999Max, Method::Chan1997, Method::Laas2015, Method::Patera2005].into_iter().zip(out[4..].chunks_mut(3)) {
            if let Ok(p) = e.probability(method) { out.copy_from_slice(&[p.value, p.lower, p.upper]); }
        }
    }
    0
}

/// What there is about each of `n` pairs besides probabilities, and for methods of one's own: position in the plane and standard deviations as above, but without a turn of the axes if the
/// covariance between them is up to `zero`; the distance (m), the square of the Mahalanobis distance, the duration of the encounter (s), and the probability of Patera2005 with
/// at most so many `evaluations`; then the rows of the matrix from the inertial axes to the plane. Not numbers where there is no result. Returns -1 for an unknown name of a local orbital frame.
/// # Safety
/// `pairs` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_encounters(mu: f64, plane: i32, first: &Kind, second: &Kind, zero: f64, evaluations: u32, n: usize, pairs: *const Pair, out: *mut [f64; 14]) -> i32 {
    let (Some(first), Some(second)) = (unsafe { representation(first) }, unsafe { representation(second) }) else { return -1 };
    for (pair, out) in unsafe { slice::from_raw_parts(pairs, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        *out = numbers(Passage::new(mu, pair.satellites([first, second]), side(plane)), pair.radius, zero, evaluations);
    }
    0
}

/// The same for the objects of a conjunction data message, whose positions and velocities also go to `states`, in their inertial frame, which is GCRF for those in a frame that turns with the Earth. Returns -1 for another message, or one without
/// what is needed.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn orekit_rs_ccsds_encounter(ctx: &Context, file: &File, plane: i32, radius: f64, zero: f64, evaluations: u32, out: &mut [f64; 14], states: &mut [[Vector3; 2]; 2]) -> i32 {
    let File::Cdm(cdm) = file else { return -1 };
    let Ok(c) = Conjunction::from_message(cdm, &ctx.earth).map_err(keep) else { return -1 };
    *out = numbers(c.passage(side(plane)), radius, zero, evaluations);
    *states = c.places.map(|p| [p.position, p.velocity]);
    0
}

fn side(plane: i32) -> Plane { if plane == 0 { Plane::Default } else { Plane::Valsecchi } }

fn numbers(p: Passage, radius: f64, zero: f64, evaluations: u32) -> [f64; 14] {
    let mut out = [f64::NAN; 14];
    if let Ok(e) = p.encounter(radius, zero) {
        out[..4].copy_from_slice(&[e.x, e.y, e.sigma_x, e.sigma_y]);
        if let Ok(p) = e.patera(|f| trapezoid(f, evaluations)) { out[7] = p.value; }
    }
    out[4] = p.miss_distance();
    if let Ok(m) = p.projection() { out[8..].copy_from_slice(m.as_flattened()); }
    if let Ok(d) = p.squared_distance(zero) { out[5] = d; }
    if let Ok(t) = p.duration(radius) { out[6] = t; }
    out
}

impl Pair {
    fn satellites(&self, about: [Representation; 2]) -> [Satellite<'_>; 2] {
        std::array::from_fn(|i| {
            let [position, velocity, acceleration] = self.places[i];
            Satellite { place: Place { position, velocity, acceleration }, covariance: &self.covariances[i], about: about[i] }
        })
    }
}
