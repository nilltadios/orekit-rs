//! Covariance matrices of the state of a satellite: propagation with a state transition matrix, and changes of variables
//! and local orbital frames.
use crate::lof::Lof;
use crate::math::matrix::{inverse, multiply, transform_covariance, Matrix6, IDENTITY};
use crate::math::Vector3;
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

/// Converts a covariance at a place on an orbit around a body with attraction `mu`; `None` if the variables cannot describe
/// the orbit.
pub fn convert(covariance: &Matrix6, at: &Place, mu: f64, from: Representation, to: Representation) -> Option<Matrix6> {
    use Representation::{Inertial, Local};
    use Variables::Cartesian;
    if from == to { return Some(*covariance); }
    match (from, to) {
        (Inertial(from), Inertial(to)) => {
            let change = multiply(&with_respect_to_cartesian(to, at, mu)?, &with_respect_to_variables(from, at, mu)?);
            Some(transform_covariance(&change, covariance))
        }
        (Inertial(from), Local(axes)) => {
            let cartesian = convert(covariance, at, mu, Inertial(from), Inertial(Cartesian))?;
            Some(transform_covariance(&at.transform(axes, mu).jacobian(), &cartesian))
        }
        (Local(axes), Inertial(to)) => {
            let cartesian = transform_covariance(&at.transform(axes, mu).inverse().jacobian(), covariance);
            convert(&cartesian, at, mu, Inertial(Cartesian), Inertial(to))
        }
        (Local(from), Local(to)) => Some(transform_covariance(&at.transform(from, mu).inverse().then(&at.transform(to, mu)).jacobian(), covariance)),
    }
}

/// Derivatives of the variables with respect to Cartesian coordinates.
fn with_respect_to_cartesian(variables: Variables, at: &Place, mu: f64) -> Option<Matrix6> {
    if variables == Variables::Cartesian { Some(IDENTITY) } else { variables.jacobian_from_cartesian(at.position, at.velocity, mu) }
}

fn with_respect_to_variables(variables: Variables, at: &Place, mu: f64) -> Option<Matrix6> {
    if variables == Variables::Cartesian { Some(IDENTITY) } else { inverse(&variables.jacobian_from_cartesian(at.position, at.velocity, mu)?, 0.0) }
}

impl Place {
    pub(crate) fn transform(&self, axes: Lof, mu: f64) -> crate::frames::Transform {
        let p = self.position;
        let r2 = p.norm_sq();
        let a = if self.acceleration.norm_sq() == 0.0 { p.scale(-mu / (r2 * r2.sqrt())) } else { self.acceleration };
        axes.transform(p, self.velocity, a)
    }
}
