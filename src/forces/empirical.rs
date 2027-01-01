//! Accelerations that stand for what no model explains (`org.orekit.forces.empirical`).
use super::{tabled, Adjustable, Satellite, Spans};
use crate::attitude::Attitude;
use crate::math::{fast, Rotation, Vector3};
use crate::parameters::{Driver, Models, Shared};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};
use std::f64::consts::TAU;

/// `ParametricAcceleration` and `TimeSpanParametricAcceleration`: a size along a direction. As in Orekit, the integration does not
/// restart where one size follows another.
#[derive(Clone, Debug)]
pub struct Empirical { pub direction: Direction, pub(super) parameters: Vec<Adjustable>, sizes: Spans<(Size, Vec<usize>)> }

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

/// A signed size (m/s^2) for each date. Its parameters are elsewhere.
#[derive(Clone, Debug)]
pub enum Size {
    /// `PolynomialAccelerationModel`. As in Orekit it is the value one second later, since each partial sum is added once too often.
    Polynomial { reference: Epoch },
    /// `HarmonicAccelerationModel`: `omega` in rad/s, with an amplitude and a phase as parameters.
    Harmonic { reference: Epoch, omega: f64 },
}

const SCALE: f64 = 1.0 / (1 << 20) as f64;

impl Size {
    /// With its parameters, called `<prefix>[0]` and so on.
    pub fn polynomial(prefix: &str, reference: Epoch, parameters: &[f64]) -> (Self, Vec<Driver>) {
        (Self::Polynomial { reference }, parameters.iter().enumerate().map(|(i, c)| Driver::of(&format!("{prefix}[{i}]"), 0.0, SCALE, Driver::FREE).with(*c)).collect())
    }

    /// A multiple of the frequency of a period (s), with its parameters `<prefix> γ` and `<prefix> φ`.
    pub fn harmonic(prefix: &str, reference: Epoch, period: f64, multiple: i32, amplitude: f64, phase: f64) -> (Self, Vec<Driver>) {
        let drivers = vec![Driver::of(&format!("{prefix} \u{3b3}"), 0.0, SCALE, Driver::FREE).with(amplitude), Driver::of(&format!("{prefix} \u{3c6}"), 0.0, 1.0 / (1 << 23) as f64, [-TAU, TAU]).with(phase)];
        (Self::Harmonic { reference, omega: multiple as f64 * TAU / period }, drivers)
    }

    /// Sizes that follow each other, first with one for all dates. They keep the names of their parameters.
    pub fn followed(size: (Self, Vec<Driver>)) -> Models<Self> { Models::always(size, &[]) }

    /// The size, given parameter `k` by `parameter(k)` for each `k` that it takes.
    fn at(&self, date: Epoch, takes: &[usize], parameter: impl Fn(usize) -> f64) -> f64 {
        match self {
            Self::Polynomial { reference } => {
                let dt = date.since(*reference);
                takes.iter().rev().fold(0.0, |sum, &k| sum + (sum * dt + parameter(k)))
            }
            Self::Harmonic { reference, omega } => parameter(takes[0]) * fast::sin(date.since(*reference) * omega + parameter(takes[1])),
        }
    }
}

impl Empirical {
    /// One size for all dates.
    pub fn always(direction: Direction, size: (Size, Vec<Driver>)) -> Self { Self::following(direction, Size::followed(size)) }

    /// Sizes that follow each other. Their parameters have the names that they were given; those with the same one are one.
    pub fn following(direction: Direction, sizes: Models<Size>) -> Self {
        let Shared { drivers, models } = sizes.share();
        Self { direction, parameters: tabled(drivers), sizes: Spans::of(models.into_iter().map(|(from, size, takes)| (from, (size, takes)))) }
    }

    /// Whether one size follows another.
    pub(crate) fn changes(&self) -> bool { self.sizes.values().nth(1).is_some() }

    /// The size at a date, and which parameters it takes.
    pub(super) fn size(&self, date: Epoch) -> &(Size, Vec<usize>) { self.sizes.at(date) }

    /// The size at a date with derivatives.
    pub(crate) fn field_size<T: Scalar>(&self, at: &FieldEpoch<T>) -> T {
        let (size, takes) = self.size(at.date);
        let parameter = |k: usize| T::from(self.parameters[k].driver.value());
        match size {
            Size::Polynomial { reference } => { let dt = at.since_epoch(*reference); takes.iter().rev().fold(T::ZERO, |sum, &k| sum + (sum * dt + parameter(k))) }
            Size::Harmonic { reference, omega } => parameter(takes[0]) * Scalar::sin(at.since_epoch(*reference) * *omega + parameter(takes[1])),
        }
    }

    pub(super) fn acceleration(&self, s: &Satellite, earth: Rotation) -> Vector3 {
        let direction = match &self.direction {
            Direction::Inertial(u) => *u,
            Direction::Satellite(u) => s.attitude.apply_inverse(*u),
            Direction::Following(u, law) => s.turned(law, earth).apply_inverse(*u),
        };
        let (size, takes) = self.size(s.date);
        direction.scale(size.at(s.date, takes, |k| self.parameters[k].driver.value()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_sizes_change() {
        let size = |prefix: &str| Size::polynomial(prefix, Epoch::J2000, &[1.0]);
        let one = || Direction::Inertial(Vector3::PLUS_I);
        assert!(!Empirical::always(one(), size("a")).changes());
        let mut two = Size::followed(size("a"));
        two.after(size("b"), Epoch::J2000, crate::time::Scale::Tai);
        assert!(Empirical::following(one(), two).changes());
    }
}
