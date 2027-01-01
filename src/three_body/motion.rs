//! Motion under two bodies: `CR3BPForceModel`, `STMEquations` and their numerical propagation.
use crate::math::gradient::{Real, Triple};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::propagation::{integrate, Action, Event, Failure, Outcome, Problem, Steps};
use std::array::from_fn;

/// Position, velocity and mass (kg).
pub type State = [f64; 7];
/// A state and, by rows, its derivatives with respect to position and velocity at the start.
pub type WithTransition = [f64; 43];

/// The potential in the turning frame with its derivatives, those of second order as xx, xy, yy, xz, yz, zz.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Potential { pub value: f64, pub slope: [f64; 3], pub curvature: [f64; 6] }

/// First and second index of each element of a curvature.
const PAIRS: [[usize; 2]; 6] = [[0, 0], [0, 1], [1, 1], [0, 2], [1, 2], [2, 2]];

/// `mass` divided by the distance from a body. The order of the operations is that of Hipparchus' `DerivativeStructure`.
#[inline(always)]
fn attraction(mass: f64, d: [f64; 3], curved: bool) -> Potential {
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let value = mass / r;
    let dr = d.map(|d| d / r);
    let slope = dr.map(|dr| (0.0 - value * dr) / r);
    let curvature = if !curved { [0.0; 6] } else {
        PAIRS.map(|[i, j]| {
            if i == j {
                let ddr = (1.0 - dr[i] * dr[i]) / r;
                (0.0 - value * ddr - 2.0 * (slope[i] * dr[i])) / r
            } else {
                let ddr = (0.0 - dr[i] * dr[j]) / r;
                (0.0 - value * ddr - slope[j] * dr[i] - slope[i] * dr[j]) / r
            }
        })
    };
    Potential { value, slope, curvature }
}

#[inline(always)]
fn total(mu: f64, [x, y, z]: [f64; 3], curved: bool) -> Potential {
    let other = -mu + 1.0;
    let (a, b) = (attraction(other, [x + mu, y, z], curved), attraction(mu, [x - other, y, z], curved));
    let turning = [x, y, 0.0];
    let bent = [1.0, 0.0, 1.0, 0.0, 0.0, 0.0];
    Potential { value: a.value + b.value + (x * x + y * y) * 0.5 + mu * other * 0.5, slope: from_fn(|i| a.slope[i] + b.slope[i] + turning[i] + 0.0),
        curvature: from_fn(|i| a.curvature[i] + b.curvature[i] + bent[i] + 0.0) }
}

/// The potential of the attraction of both bodies and of the turning frame.
pub fn potential(mu: f64, position: Vector3) -> Potential { total(mu, [position.x, position.y, position.z], true) }

/// Acceleration of a state with or without derivatives, as `CR3BPForceModel` has it: with them, divisions round differently.
pub(crate) fn restricted<T: Real>(mu: f64, Triple([x, y, z]): Triple<T>, Triple([vx, vy, _]): Triple<T>) -> Triple<T> {
    let other = -mu + 1.0;
    let slope = |mass: f64, d: [T; 3]| {
        let r = (d[0].square() + d[1].square() + d[2].square()).sqrt();
        let value = T::constant(mass) / r;
        d.map(|d| (T::ZERO - value * (d * 2.0 / (r * 2.0))) / r)
    };
    let (a, b) = (slope(other, [x + T::constant(mu), y, z]), slope(mu, [x - T::constant(other), y, z]));
    Triple([a[0] + b[0] + x + vy * 2.0, a[1] + b[1] + y - vx * 2.0, a[2] + b[2]])
}

/// `N` is 7 for a [`State`] and 43 with derivatives.
struct Flow { mu: f64, stop: bool }

impl<const N: usize> Problem<N> for Flow {
    const CONTROLLED: usize = 7;

    #[inline(always)]
    fn slope(&mut self, _t: f64, y: &[f64; N]) -> [f64; N] {
        let Potential { slope: [x, yy, z], curvature: [xx, xy, y2, xz, yz, zz], .. } = total(self.mu, [y[0], y[1], y[2]], N > 7);
        let mut out = [0.0; N];
        out[..6].copy_from_slice(&[y[3], y[4], y[5], x + 2.0 * y[4], yy - 2.0 * y[3], z].map(|c| 0.0 + c));
        if N > 7 {
            let (phi, change) = (&y[7..43], &mut out[7..43]);
            change[..18].copy_from_slice(&phi[18..]);
            for l in 0..6 {
                let column: [f64; 5] = from_fn(|i| phi[6 * i + l]);
                let by = |a: [f64; 3]| 0.0 + a[0] * column[0] + a[1] * column[1] + a[2] * column[2];
                change[18 + l] = by([xx, xy, xz]) + 2.0 * column[4];
                change[24 + l] = by([xy, y2, yz]) + -2.0 * column[3];
                change[30 + l] = by([xz, yz, zz]);
            }
        }
        out
    }
    fn events(&self) -> Vec<Event> {
        let crossing = Event { max_check: 3600.0, threshold: 1e-10, max_calls: 100, action: Action::Stop };
        if self.stop { vec![crossing] } else { Vec::new() }
    }
    fn switch(&mut self, _event: usize, _t: f64, y: &[f64; N]) -> f64 { y[1] }
}

/// Follows a state, with or without derivatives, for a time that may be negative. `output` gets the index and state for each of the
/// times `wanted`, which go in the same direction. With `stop`, the motion ends where it crosses the plane y = 0.
pub fn propagate<const N: usize>(mu: f64, state: &[f64; N], time: f64, stop: bool, steps: &Steps<7>, wanted: &[f64], mut output: impl FnMut(usize, &[f64; N]))
    -> Result<Outcome<N>, Failure> {
    const { assert!(N == 7 || N == 43) };
    let mut limits = Steps { min: steps.min, max: steps.max, absolute: [0.0; N], relative: [0.0; N] };
    limits.absolute[..7].copy_from_slice(&steps.absolute);
    limits.relative[..7].copy_from_slice(&steps.relative);
    integrate(&mut Flow { mu, stop }, state, time, &limits, wanted, |i, y, _| output(i, y))
}

/// The state with derivatives of itself.
pub fn with_transition(state: &State) -> WithTransition {
    from_fn(|i| if i < 7 { state[i] } else if (i - 7).is_multiple_of(7) { 1.0 } else { 0.0 })
}

/// The derivatives as a matrix.
pub fn transition(y: &WithTransition) -> Matrix6 { from_fn(|i| from_fn(|j| y[7 + 6 * i + j])) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivatives_begin_with_ones_in_the_diagonal() {
        let y = with_transition(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]);
        assert_eq!(y[..7], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]);
        assert_eq!(transition(&y), from_fn(|i| from_fn(|j| f64::from(u8::from(i == j)))));
        let mut y = y;
        for i in 7..43 { y[i] = i as f64; }
        assert_eq!(transition(&y)[1], [13.0, 14.0, 15.0, 16.0, 17.0, 18.0]);
    }
}
