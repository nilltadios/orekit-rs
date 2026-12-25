//! Slow motions of the Earth's axis tabulated every three hours and interpolated.
use super::equinox::teme_to_gcrf_static;
use super::poisson::Arguments;
use super::series::XYS;
use crate::math::Rotation;
use crate::time::Epoch;
use std::array::from_fn;

const STEP: f64 = 10800.0;
const N: usize = 10;
/// Barycentric weights for ten equally spaced points: alternating binomial coefficients.
const WEIGHTS: [f64; N] = [-1.0, 9.0, -36.0, 84.0, -126.0, 126.0, -84.0, 36.0, -9.0, 1.0];

/// Values over a time span. The nodes sit at fixed instants, so results depend neither on the span nor on the order
/// of calls.
#[derive(Clone, Debug)]
struct Table<const K: usize> { first: i64, nodes: Vec<[f64; K]> }

impl<const K: usize> Table<K> {
    fn new(from: Epoch, to: Epoch, value: impl Fn(Epoch) -> [f64; K]) -> Self {
        let node = |d: Epoch| (d.0.seconds).div_euclid(STEP as i64);
        let first = node(from.min(to)) - (N as i64 / 2 - 1);
        let last = node(from.max(to)) + N as i64 / 2;
        Self { first, nodes: (first..=last).map(|k| value(Epoch::J2000_TAI.shifted(k as f64 * STEP))).collect() }
    }

    /// Interpolated values, or `None` outside the table.
    fn at(&self, date: Epoch) -> Option<[f64; K]> {
        let k = date.0.seconds.div_euclid(STEP as i64);
        let start = usize::try_from(k - (N as i64 / 2 - 1) - self.first).ok()?;
        let nodes: &[[f64; K]; N] = self.nodes.get(start..start + N)?.try_into().ok()?;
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

/// Fast precession-nutation: table of the IERS X, Y, s+XY/2 values.
#[derive(Clone, Debug)]
pub struct NutationGrid(Table<3>);

impl NutationGrid {
    pub fn new(from: Epoch, to: Epoch) -> Self { Self(Table::new(from, to, |d| XYS.value(&Arguments::new(d)))) }
    /// Interpolated values, or `None` outside the table.
    pub fn at(&self, date: Epoch) -> Option<[f64; 3]> { self.0.at(date) }
}

/// Fast rotation from TEME to GCRF.
#[derive(Clone, Debug)]
pub struct TemeGrid(Table<4>);

impl TemeGrid {
    pub fn new(from: Epoch, to: Epoch) -> Self {
        // close to the identity, so the quaternion does not change sign
        Self(Table::new(from, to, |d| { let q = teme_to_gcrf_static(d); [q.q0, q.q1, q.q2, q.q3] }))
    }
    pub fn at(&self, date: Epoch) -> Rotation {
        self.0.at(date).map_or_else(|| teme_to_gcrf_static(date), |[a, b, c, d]| Rotation::new(a, b, c, d))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// At nodes of the tables, right beside them, between them and at both ends.
    #[test]
    fn as_exact_as_the_series() {
        let node = Epoch::J2000_TAI.shifted(-27000.0 * STEP);
        let (from, to) = (node.shifted(1234.5), node.shifted(24.0 * STEP));
        let (nutation, teme) = (NutationGrid::new(from, to), TemeGrid::new(to, from));
        let far = |a: &[f64], b: &[f64]| a.iter().zip(b).fold(0.0, |far, (x, y)| f64::max(far, if x.is_nan() { 1.0 } else { (x - y).abs() }));
        for i in 0..160 {
            let date = match i % 4 { 0 => node.shifted((i / 4 % 24 + 1) as f64 * STEP), 1 => from.shifted(i as f64 * 1601.7), 2 => from.shifted(i as f64 / 1e3), _ => to.shifted(-i as f64 / 7e3) };
            assert!(far(&nutation.at(date).unwrap(), &XYS.value(&Arguments::new(date))) < 3e-18, "{i}");
            let ([q0, rest @ ..], q) = (teme.0.at(date).unwrap(), teme_to_gcrf_static(date));
            assert!(far(&[q0], &[q.q0]) < 1e-15 && far(&rest, &[q.q1, q.q2, q.q3]) < 3e-16, "{i}: {rest:?} {q:?}");
        }
        assert!(nutation.at(from.shifted(-6.0 * STEP)).is_none() && nutation.at(to.shifted(6.0 * STEP)).is_none());
    }
}
