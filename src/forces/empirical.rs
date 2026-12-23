//! Accelerations that stand for what no model explains (`org.orekit.forces.empirical`).
use super::{Satellite, Spans};
use crate::attitude::Attitude;
use crate::math::{fast, Rotation, Vector3};
use crate::time::Epoch;

/// `ParametricAcceleration` and `TimeSpanParametricAcceleration`: a size along a direction. As in Orekit, the integration does not
/// restart where one size follows another.
#[derive(Clone, Debug)]
pub struct Empirical { pub direction: Direction, pub sizes: Spans<Size> }

/// Where an acceleration points; its length matters.
#[derive(Clone, Copy, Debug)]
pub enum Direction {
    /// In GCRF.
    Inertial(Vector3),
    /// In the axes of the satellite.
    Satellite(Vector3),
    /// In axes that follow another law than the satellite.
    Following(Vector3, Attitude),
}

/// A signed size (m/s^2) for each date.
#[derive(Clone, Debug)]
pub enum Size {
    /// `PolynomialAccelerationModel`, given its parameters. As in Orekit it is the value one second later, since each partial sum
    /// is added once too often.
    Polynomial { reference: Epoch, parameters: Vec<f64> },
    /// `HarmonicAccelerationModel`: `omega` in rad/s.
    Harmonic { reference: Epoch, omega: f64, amplitude: f64, phase: f64 },
}

impl Size {
    /// A multiple of the frequency of a period (s).
    pub fn harmonic(reference: Epoch, period: f64, multiple: i32, amplitude: f64, phase: f64) -> Self {
        Self::Harmonic { reference, omega: multiple as f64 * std::f64::consts::TAU / period, amplitude, phase }
    }

    fn at(&self, date: Epoch) -> f64 {
        match self {
            Self::Polynomial { reference, parameters } => {
                let dt = date.since(*reference);
                parameters.iter().rev().fold(0.0, |sum, c| sum + (sum * dt + c))
            }
            Self::Harmonic { reference, omega, amplitude, phase } => amplitude * fast::sin(date.since(*reference) * omega + phase),
        }
    }
}

impl Empirical {
    pub(super) fn acceleration(&self, s: &Satellite, earth: Rotation) -> Vector3 {
        let direction = match &self.direction {
            Direction::Inertial(u) => *u,
            Direction::Satellite(u) => s.attitude.apply_inverse(*u),
            Direction::Following(u, law) => law.rotation(s.p, s.v, || earth).apply_inverse(*u),
        };
        direction.scale(self.sizes.at(s.date).at(s.date))
    }
}
