//! What a filter adds to the covariance of its prediction, for what the forces leave out.
use super::filter::Matrix;
use crate::covariance::Place;
use crate::lof::Lof;
use crate::math::matrix::{transform_covariance, Matrix6};
use crate::math::polynomial::Polynomial;

/// With a row and a column for each unknown of the filter.
#[derive(Clone, Copy, Debug)]
pub enum Noise<'a> {
    /// The same for each measurement, as `ConstantProcessNoise`.
    Constant(&'a [Vec<f64>]),
    /// As `UnivariateProcessNoise`: standard deviations by the number of seconds since the measurement before, of position and velocity in a local orbital frame and then of the parameters.
    Growing(Lof, &'a [Polynomial]),
    /// The same for parameters only.
    Drifting(&'a [Polynomial]),
}

impl Noise<'_> {
    /// After `dt` seconds, for an orbit now at `place`. `change` has the derivatives of the elements that the covariance is about, if it is not about position and velocity.
    pub(super) fn after(&self, dt: f64, place: &Place, mu: f64, change: Option<&Matrix6>) -> Matrix {
        let (axes, deviations) = match self {
            Self::Constant(matrix) => return matrix.to_vec(),
            Self::Growing(axes, deviations) => (axes, deviations),
            Self::Drifting(deviations) => return (0..deviations.len()).map(|i| (0..deviations.len()).map(|j| if i == j { let d = deviations[i].value(dt); d * d } else { 0.0 }).collect()).collect(),
        };
        let variance = |i: usize| { let d = deviations[i].value(dt); d * d };
        let mut all = vec![vec![0.0; deviations.len()]; deviations.len()];
        for (i, row) in all.iter_mut().enumerate().skip(6) { row[i] = variance(i); }
        let local: Matrix6 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { variance(i) } else { 0.0 }));
        let Ok(axes) = place.transform(*axes, mu) else { return vec![vec![f64::NAN; deviations.len()]; deviations.len()] };
        let mut orbit = transform_covariance(&axes.inverse().jacobian(), &local);
        if let Some(change) = change { orbit = transform_covariance(change, &orbit); }
        for (row, orbit) in all.iter_mut().zip(orbit) { row[..6].copy_from_slice(&orbit); }
        all
    }
}
