//! The circular restricted three-body problem: a body without influence near two others that circle each other. Lengths are in units of the
//! distance of the two, times such that they turn by one radian in one unit, and positions are in the frame that turns with them, whose origin
//! is their center of mass and whose x axis points to the smaller one ([`crate::bodies::BodyAxes::Rotating`]).
mod motion;
mod orbits;
mod richardson;
mod shooting;
pub(crate) use motion::restricted;
pub use motion::{potential, propagate, transition, with_transition, Potential, State, WithTransition};
pub use orbits::{Kind, Orbit};
pub use richardson::{Near, Richardson};
pub(crate) use shooting::{in_order, least_change, no_component};
pub use shooting::{Patch, Shooting};

use crate::bodies::{BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::errors::Error;
use crate::math::fast::cbrt;
use crate::math::roots::{find_ends, solve_to, Accuracy};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

const ASTRONOMICAL_UNIT: f64 = 149597870700.0;

/// Usual distance (m) of the Earth and the Moon.
pub const MOON_DISTANCE: f64 = 384400000.0;

/// Usual distance (m) of the Sun and the center of mass of Earth and Moon in a year.
pub fn earth_moon_distance(year: i32) -> f64 { (1.00000261 + 0.00000562 * century(year)) * ASTRONOMICAL_UNIT }

/// Usual distance (m) of the Sun and Jupiter in a year.
pub fn jupiter_distance(year: i32) -> f64 { (5.20288700 - 0.00011607 * century(year)) * ASTRONOMICAL_UNIT }

fn century(year: i32) -> f64 { 0.01 * (year as f64 - 2000.0) }

/// Two bodies in the units of the problem.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct System {
    /// Mass of the smaller body in units of both.
    pub mu: f64,
    /// Distance of the bodies (m).
    pub distance: f64,
    /// Orekit's unit of velocity (m/s).
    pub speed: f64,
    /// Orbital period of the bodies (s).
    pub period: f64,
    /// Lagrange points L1 to L5.
    pub points: [Vector3; 5],
    /// Distances of L1 and L2 from the smaller body, and of L3 from the larger one.
    pub gammas: [f64; 3],
}

impl System {
    /// `gm` is the gravitational coefficient (m^3/s^2) of the larger body. An error if a Lagrange point cannot be found.
    pub fn new(gm: f64, mu: f64, distance: f64) -> Result<Self, Error> {
        let speed = (gm / distance).sqrt();
        // where the forces along the axis cancel
        let point = |start: f64, limits: (f64, f64), [larger, smaller]: [f64; 2]| {
            let f = |x: f64| {
                let (a, b) = (x + mu, x + mu - 1.0);
                x * a * a * b * b + larger * ((1.0 - mu) * b * b) + smaller * (mu * a * a)
            };
            let [low, high] = find_ends(f, start, [limits.0, limits.1], 1e-6, 10_000)?;
            Ok::<_, Error>(solve_to(f, (low, high), Accuracy { absolute: 1e-3, relative: 1e-14, value: 0.0 }, 10_000)?)
        };
        let near = cbrt(mu / 3.0);
        let x1 = point(1.0 - near, (-mu, 1.0 - mu), [-1.0, 1.0])?;
        let x2 = point(1.0 + near, (1.0 - mu, 2.0), [-1.0, -1.0])?;
        let x3 = point(-(1.0 + 5.0 * mu / 12.0), (-2.0, -mu), [1.0, 1.0])?;
        let height = 3.0f64.sqrt() / 2.0;
        let on_axis = |x| Vector3::new(x, 0.0, 0.0);
        Ok(Self { mu, distance, speed, period: 2.0 * PI * distance / speed, gammas: [1.0 - mu - x1, x2 - (1.0 - mu), -mu - x3],
            points: [on_axis(x1), on_axis(x2), on_axis(x3), Vector3::new(0.5 - mu, height, 0.0), Vector3::new(0.5 - mu, -height, 0.0)] })
    }

    /// Two bodies of the solar system.
    pub fn of(ephemeris: &Ephemeris, larger: Center, smaller: Center, distance: f64) -> Result<Self, Error> {
        Self::new(ephemeris.gm_of(larger), ephemeris.mass_ratio(larger, smaller), distance)
    }

    /// Date after a time in the units of the problem.
    pub fn date(&self, start: Epoch, time: f64) -> Epoch { start.shifted(time * self.period / (2.0 * PI)) }

    /// Position, velocity (m, s) and acceleration in another frame of a position and velocity in the units of the problem, for two bodies at
    /// their real distance at that date, as Orekit's `getRealAPV` gives them.
    pub fn to_real(&self, ephemeris: &Ephemeris, [larger, smaller]: [Center; 2], [position, velocity]: [Vector3; 2], at: Moment, frame: BodyFrame) -> [Vector3; 3] {
        let equator = BodyFrame::new(larger, BodyAxes::Equator);
        let distance = ephemeris.position_in(smaller, equator, at).norm();
        let speed = (ephemeris.gm_of(larger) / distance).sqrt();
        let rotating = BodyFrame::new(larger, BodyAxes::Rotating { other: smaller, ratio: self.mu });
        let state = ephemeris.full_transform(rotating, equator, at).apply([position.scale(distance), velocity.scale(speed), Vector3::ZERO]);
        ephemeris.full_transform(equator, frame, at).apply(state)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nothing_moves_at_the_lagrange_points() {
        let system = System::new(3.986004415e14, 0.01215, MOON_DISTANCE).unwrap();
        for p in system.points { assert!(potential(system.mu, p).slope.iter().all(|c| c.abs() < 1e-2), "{p:?}"); }
        assert!(system.gammas[0] < system.gammas[1] && (system.period / 86400.0 - 27.4).abs() < 0.2);
    }
}
