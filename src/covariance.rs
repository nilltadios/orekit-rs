//! Covariance matrices of the state of a satellite: propagation with a state transition matrix, and changes of variables
//! and local orbital frames.
pub mod along;
mod field;
mod frames;
mod interpolation;
mod mapper;
mod propagated;
pub use field::{field_change_frame, field_shifted};
pub use frames::{change_frame, change_type, shifted, AlongField, AnyLocal, Encounter, LocalFrame, Reference, Side};
pub(crate) use interpolation::unit;
pub use interpolation::{Interpolator, Method, SmoothStep, Tabulated};
pub use mapper::{follow, follow_in, map, map_in, Dated};
pub use propagated::Propagated;

use crate::frames::Transform;
use crate::lof::{Axes, Lof};
use crate::math::matrix::{inverse, multiply, transform_covariance, Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;

/// What a covariance is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Representation {
    /// Cartesian coordinates or elements in the inertial frame of the orbit.
    Inertial(Variables),
    /// Position and velocity in a local orbital frame.
    Local(Lof),
}

/// Position (m), velocity (m/s) and acceleration (m/s^2) of the satellite, in the inertial frame.
#[derive(Clone, Copy, Debug)]
pub struct Place {
    pub position: Vector3,
    pub velocity: Vector3,
    /// Turns the local orbital frames; zero for that of the central body alone.
    pub acceleration: Vector3,
}

/// Covariance after propagation with the matrix `transition`, which must be about the same variables.
pub fn propagate(covariance: &Matrix6, transition: &Matrix6) -> Matrix6 { transform_covariance(transition, covariance) }

/// Where a covariance is converted.
pub(crate) trait Site {
    /// Derivatives of the variables with respect to Cartesian coordinates; `None` if they cannot describe the orbit.
    fn jacobian(&self, variables: Variables) -> Option<Matrix6>;
    /// Derivatives of Cartesian coordinates with respect to the variables.
    fn inverse_jacobian(&self, variables: Variables) -> Option<Matrix6> { inverse(&self.jacobian(variables)?, 0.0) }
    /// Change from the inertial frame to a local orbital frame.
    fn transform(&self, axes: Lof) -> Option<Transform>;
}

impl Site for (Place, f64) {
    fn jacobian(&self, variables: Variables) -> Option<Matrix6> { variables.jacobian_from_cartesian(self.0.position, self.0.velocity, self.1).ok() }
    fn transform(&self, axes: Lof) -> Option<Transform> { Some(self.0.transform(axes, self.1)) }
}

impl Site for Orbit {
    fn jacobian(&self, variables: Variables) -> Option<Matrix6> { self.jacobian(variables).ok() }
    fn inverse_jacobian(&self, variables: Variables) -> Option<Matrix6> {
        // where the derivatives do not exist, Orekit goes on with an orbit without covariance
        inverse(&self.jacobian(variables).ok()?, 0.0)
    }
    fn transform(&self, axes: Lof) -> Option<Transform> { local(axes, [self.position, self.velocity, self.acceleration().ok()?]) }
}

/// Change to a local orbital frame, if it exists.
fn local(axes: Lof, [p, v, a]: [Vector3; 3]) -> Option<Transform> {
    let momentum = p.cross(v);
    // an equatorial orbit has no node
    if axes.axes == Axes::Eqw && momentum.x == 0.0 && momentum.y == 0.0 { None } else { Some(axes.transform(p, v, a)) }
}

/// Converts a covariance at a place on an orbit around a body with attraction `mu`; `None` if the variables cannot describe
/// the orbit.
pub fn convert(covariance: &Matrix6, at: &Place, mu: f64, from: Representation, to: Representation) -> Option<Matrix6> {
    convert_at(covariance, &(*at, mu), from, to)
}

pub(crate) fn convert_at(covariance: &Matrix6, at: &impl Site, from: Representation, to: Representation) -> Option<Matrix6> {
    use Representation::{Inertial, Local};
    use Variables::Cartesian;
    if from == to { return Some(*covariance); }
    match (from, to) {
        (Inertial(from), Inertial(to)) => {
            let change = multiply(&with_respect_to_cartesian(to, at)?, &with_respect_to_variables(from, at)?);
            Some(transform_covariance(&change, covariance))
        }
        (Inertial(from), Local(axes)) => {
            let cartesian = convert_at(covariance, at, Inertial(from), Inertial(Cartesian))?;
            Some(transform_covariance(&at.transform(axes)?.jacobian(), &cartesian))
        }
        (Local(axes), Inertial(to)) => {
            let cartesian = transform_covariance(&at.transform(axes)?.inverse().jacobian(), covariance);
            convert_at(&cartesian, at, Inertial(Cartesian), Inertial(to))
        }
        (Local(from), Local(to)) => Some(transform_covariance(&at.transform(from)?.inverse().then(&at.transform(to)?).jacobian(), covariance)),
    }
}

/// Derivatives of the variables with respect to Cartesian coordinates.
fn with_respect_to_cartesian(variables: Variables, at: &impl Site) -> Option<Matrix6> {
    if variables == Variables::Cartesian { Some(IDENTITY) } else { at.jacobian(variables) }
}

fn with_respect_to_variables(variables: Variables, at: &impl Site) -> Option<Matrix6> {
    if variables == Variables::Cartesian { Some(IDENTITY) } else { at.inverse_jacobian(variables) }
}

impl Place {
    pub(crate) fn transform(&self, axes: Lof, mu: f64) -> Transform {
        let p = self.position;
        let r2 = p.norm_sq();
        let a = if self.acceleration.norm_sq() == 0.0 { p.scale(-mu / (r2 * r2.sqrt())) } else { self.acceleration };
        axes.transform(p, self.velocity, a)
    }
}
