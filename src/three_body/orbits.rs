//! Halo and Lyapunov orbits: starting values, their correction until the orbit closes, and the way onto their manifolds.
use super::{propagate, transition, with_transition, Richardson, State, System, WithTransition};
use crate::math::eigen::{decompose, EPSILON};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::propagation::{Failure, Outcome, Steps};
use crate::time::TimeOffset;

/// The mass (kg) that Orekit gives a spacecraft of which nothing else is known. It has a part in the size of the first step.
pub(super) const MASS: f64 = 1000.0;

const ITERATIONS: u32 = 30;
const STEPS: Steps<7> = Steps { min: 1e-12, max: 0.001, absolute: [1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-6], relative: [0.0; 7] };

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// The motion could not be followed.
    Lost(Failure),
    /// The motion does not cross the plane y = 0 within the period.
    NoCrossing,
    /// The equations have no solution.
    Singular,
    /// There are not enough variables for the constraints.
    Unsolvable,
}

/// How to correct an orbit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Changes x and the velocity along y.
    Halo,
    /// Changes the velocity along y only.
    Lyapunov,
}

/// A periodic orbit, given by a point on it, in the units of the problem.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Orbit { pub position: Vector3, pub velocity: Vector3, pub period: f64 }

pub(super) fn state([p, v]: [Vector3; 2]) -> State { [p.x, p.y, p.z, v.x, v.y, v.z, MASS] }

/// The time as it is between two dates.
pub(super) fn between_dates(time: f64) -> f64 { TimeOffset::from_f64(time).to_f64() }

impl Orbit {
    /// First guess of a halo orbit that reaches `height` (m) out of the plane.
    pub fn halo(series: &Richardson, height: f64, northern: bool) -> Self {
        let [position, velocity] = series.halo(height, northern, 0.0, 0.0);
        Self { position, velocity, period: series.halo_period(height) }
    }

    /// First guess of an orbit in the plane that is `width` (m) wide.
    pub fn lyapunov(series: &Richardson, width: f64) -> Self {
        let [position, velocity] = series.lyapunov(width, 0.0, 0.0);
        Self { position, velocity, period: series.lyapunov_period(width) }
    }

    /// Changes the start until the orbit crosses the plane y = 0 at right angles after half a period. As in Orekit, the result is the last
    /// of 30 attempts if none is good enough.
    pub fn corrected(&self, system: &System, kind: Kind) -> Result<Self, Error> {
        let mut orbit = *self;
        for _ in 0..ITERATIONS {
            let start = with_transition(&state([orbit.position, orbit.velocity]));
            let end = propagate(system.mu, &start, between_dates(self.period), true, &STEPS, &[], |_, _| ()).map_err(Error::Lost)?;
            if end.events.is_empty() { return Err(Error::NoCrossing); }
            orbit.period = 2.0 * between_dates(end.t);
            if !orbit.improve(&end, kind) { break; }
        }
        Ok(orbit)
    }

    /// One correction, given the motion to the crossing; false if none is needed.
    fn improve(&mut self, end: &Outcome<43>, kind: Kind) -> bool {
        let phi = transition(&end.y);
        let (missing, vy) = ([-end.y[3], -end.y[5]], end.y[4]);
        let [ax, ay, az] = [end.slope[3], end.slope[4], end.slope[5]];
        match kind {
            Kind::Halo => {
                if missing[0].abs() <= 1e-8 && missing[1].abs() <= 1e-8 { return false; }
                let part = |i: usize, j: usize, a: f64| phi[i][j] - a * phi[1][j] / vy;
                let (a11, a12, a21, a22) = (part(3, 0, ax), part(3, 4, ax), part(5, 0, az), part(5, 4, az));
                let determinant = a11 * a22 - a21 * a12;
                self.position.x += (a22 * missing[0] - a12 * missing[1]) / determinant;
                self.velocity.y += (-a21 * missing[0] + a11 * missing[1]) / determinant;
            }
            Kind::Lyapunov => {
                if missing[0].abs() <= 1e-14 { return false; }
                // Orekit takes the acceleration along y here, where that along x belongs (NEW-6 in docs/UPSTREAM-FINDINGS.md)
                self.velocity.y += missing[0] / (phi[3][4] - ay * phi[1][4] / vy);
                (self.position.z, self.velocity.z) = (0.0, 0.0);
            }
        }
        true
    }

    /// Position and velocity a small step away from a state on an orbit along an eigenvector of its derivatives over one period: the second one for the
    /// `stable` manifold, else the first. `None` if there are none.
    pub fn manifold(system: &System, y: &WithTransition, stable: bool) -> Option<[Vector3; 2]> { leave(system, y, &transition(y), stable) }
}

fn leave(system: &System, y: &WithTransition, phi: &Matrix6, stable: bool) -> Option<[Vector3; 2]> {
    let size = system.speed * 1e2 / system.distance;
    let vector = decompose(phi, EPSILON)?.vectors[stable as usize].map(|c| c.re);
    let norm = vector.iter().fold(0.0, |sum, c| sum + c * c).sqrt();
    if norm == 0.0 { return None; }
    let [x, y1, z, vx, vy, vz] = vector.map(|c| c / norm);
    Some([Vector3::new(y[0], y[1], y[2]) + Vector3::new(x, y1, z).scale(size), Vector3::new(y[3], y[4], y[5]) + Vector3::new(vx, vy, vz).scale(size)])
}
