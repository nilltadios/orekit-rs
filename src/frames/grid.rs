//! Fast precession-nutation: the slow series tabulated every three hours and interpolated.
use super::poisson::Arguments;
use super::series::XYS;
use crate::time::Epoch;
use std::array::from_fn;

const STEP: f64 = 10800.0;
const N: usize = 10;
/// Barycentric weights for ten equally spaced points: alternating binomial coefficients.
const WEIGHTS: [f64; N] = [-1.0, 9.0, -36.0, 84.0, -126.0, 126.0, -84.0, 36.0, -9.0, 1.0];

/// Table of the IERS X, Y, s+XY/2 values over a time span. The nodes sit at fixed instants, so results
/// depend neither on the span nor on the order of calls.
#[derive(Clone, Debug)]
pub struct NutationGrid { first: i64, nodes: Vec<[f64; 3]> }

impl NutationGrid {
    pub fn new(from: Epoch, to: Epoch) -> Self {
        let node = |d: Epoch| (d.0.seconds).div_euclid(STEP as i64);
        let first = node(from.min(to)) - (N as i64 / 2 - 1);
        let last = node(from.max(to)) + N as i64 / 2;
        let nodes = (first..=last).map(|k| {
            XYS.value(&Arguments::new(Epoch::J2000_TAI.shifted(k as f64 * STEP)))
        }).collect();
        Self { first, nodes }
    }

    /// Interpolated values, or `None` outside the table.
    pub fn at(&self, date: Epoch) -> Option<[f64; 3]> {
        let k = date.0.seconds.div_euclid(STEP as i64);
        let start = usize::try_from(k - (N as i64 / 2 - 1) - self.first).ok()?;
        let nodes: &[[f64; 3]; N] = self.nodes.get(start..start + N)?.try_into().ok()?;
        let whole = date.0.seconds - k * STEP as i64;
        let u = (N / 2 - 1) as f64 + (whole as f64 + date.0.attos as f64 * 1e-18) / STEP;
        if u.fract() == 0.0 { return Some(nodes[u as usize]); }
        let w: [f64; N] = from_fn(|i| WEIGHTS[i] / (u - i as f64));
        let total: f64 = w.iter().sum();
        // interpolate differences from a nearby node, which keeps rounding errors small
        let base = nodes[N / 2 - 1];
        Some(from_fn(|j| base[j] + (0..N).fold(0.0, |a, i| a + w[i] * (nodes[i][j] - base[j])) / total))
    }
}
