//! Interpolation of covariances between dates: `StateCovarianceBlender` and `StateCovarianceKeplerianHermiteInterpolator`.
use super::{convert_at, Representation};
use crate::interpolation::{hermite, orbit, Nodes};
use crate::math::matrix::{transform_covariance, Matrix6, IDENTITY};
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;

/// Weight of the second of two values, from 0 to 1, for the elapsed part of the time between them.
#[derive(Clone, Copy, Debug)]
pub enum SmoothStep {
    Quadratic,
    /// Of order `2n + 1`: 0 for a straight line, 1 for the cubic step, 2 for the quintic one.
    Order(usize),
}

impl SmoothStep {
    /// `None` outside of 0 to 1.
    fn weight(self, x: f64) -> Option<f64> {
        if !unit(x) { return None; }
        let Self::Order(n) = self else {
            return Some(if (0.0..=0.5).contains(&x) { 2.0 * x * x } else { 4.0 * x - 2.0 * x * x - 1.0 });
        };
        let k = n as i32;
        let coefficient = |i: usize| if i > n { pascal(-k - 1, i - n - 1).wrapping_mul(pascal(2 * k + 1, 2 * n + 1 - i)) } else { 0 };
        Some((0..=2 * n).rev().fold(coefficient(2 * n + 1) as f64, |y, i| x * y + coefficient(i) as f64))
    }
}

fn unit(x: f64) -> bool { (-1e-10..=1.0 + 1e-10).contains(&x) }

/// Binomial coefficient, except where Hipparchus' integer divisions round.
fn pascal(k: i32, n: usize) -> i32 { (0..n as i32).fold(1i32, |c, i| c.wrapping_mul((k - i) / (i + 1))) }

#[derive(Clone, Copy, Debug)]
pub enum Method {
    /// The covariances before and after, both moved to the date with two-body motion, weighted.
    Blend(SmoothStep),
    /// Hermite interpolation of equinoctial covariances, the derivatives being those of two-body motion.
    Hermite,
}

#[derive(Clone, Copy, Debug)]
pub struct Interpolator {
    pub method: Method,
    /// The covariances used; of the derivatives, the Hermite method uses 0 to 2.
    pub nodes: Nodes,
    /// The orbits used, among which the covariances are then chosen. Their threshold has no effect.
    pub orbit: Nodes,
}

const EQUINOCTIAL: Representation = Representation::Inertial(Variables::Equinoctial(Anomaly::Mean));
const CARTESIAN: Representation = Representation::Inertial(Variables::Cartesian);

impl Interpolator {
    /// Orbit and covariance at a date, `None` where Orekit throws. The covariances are about `from`, the result about `to`.
    pub fn at(&self, dates: &[Epoch], orbits: &[Orbit], covariances: &[Matrix6], date: Epoch, from: Representation, to: Representation) -> Option<(Orbit, Matrix6)> {
        let all = Nodes { threshold: self.nodes.threshold, ..self.orbit }.around(dates, date)?;
        let (dates, orbits, covariances) = (&dates[all.clone()], &orbits[all.clone()], &covariances[all]);
        let here = orbit(dates, orbits, date, self.orbit.derivatives)?;
        let near = self.nodes.around(dates, date)?;
        let (dates, orbits, covariances) = (&dates[near.clone()], &orbits[near.clone()], &covariances[near]);
        let equinoctial = |i: usize| convert_at(&covariances[i], &orbits[i], from, EQUINOCTIAL);
        let (found, about) = match self.method {
            Method::Blend(step) => {
                if dates.len() < 2 { return None; }
                let moved = |i: usize| {
                    let mut transition = IDENTITY;
                    transition[5][0] = orbits[i].mean_motion_slope() * date.since(dates[i]);
                    convert_at(&transform_covariance(&transition, &equinoctial(i)?), &here, EQUINOCTIAL, CARTESIAN)
                };
                let (a, b) = (moved(0)?, moved(1)?);
                let w = step.weight(date.since(dates[0]) / dates[1].since(dates[0])).filter(|&w| unit(w))?;
                (from_fn(|i| from_fn(|j| a[i][j] * (1.0 - w) + b[i][j] * w)), CARTESIAN)
            }
            Method::Hermite => {
                let [found] = hermite::<36, 1>(dates, date, self.nodes.derivatives, |k| {
                    let c = equinoctial(k)?;
                    let m = orbits[k].mean_motion_slope();
                    let slope = |i, j| match (i, j) { (5, 5) => 2.0 * c[0][5] * m, (5, k) | (k, 5) => c[0][k] * m, _ => 0.0 };
                    let mut bend = [0.0; 36];
                    bend[35] = 2.0 * c[0][0] * m * m * 0.5;
                    Some([from_fn(|k| c[k / 6][k % 6]), from_fn(|k| slope(k / 6, k % 6)), bend])
                })?;
                (from_fn(|i| from_fn(|j| found[6 * i + j])), EQUINOCTIAL)
            }
        };
        Some((here, convert_at(&found, &here, about, to)?))
    }
}
