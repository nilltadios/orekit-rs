//! How the rates of a motion change with the motion itself and with parameters, by which matrices are integrated beside it.
use crate::math::matrix::{dot, Matrix6};
use crate::propagation::partials::multiply;

/// At one point.
pub(crate) enum Flow<'x> {
    /// Of position and velocity: how the acceleration changes with these, a row for each component, and with each parameter.
    Moving { factor: &'x [[f64; 6]; 3], columns: &'x [[f64; 3]] },
    /// Of elements: the same for all of their rates.
    Elements { factor: &'x Matrix6, columns: &'x [[f64; 6]] },
}

impl Flow<'_> {
    /// How a matrix changes.
    pub fn matrix(&self, m: &[f64], out: &mut [f64]) {
        match self {
            Self::Moving { factor, .. } => multiply::<6>(factor, m, out),
            Self::Elements { factor, .. } => for (i, row) in factor.iter().enumerate() { for j in 0..6 { out[6 * i + j] = (0..6).fold(0.0, |sum, k| sum + row[k] * m[j + 6 * k]); } },
        }
    }
    /// How the column of the parameter with this number changes. One that nothing depends on has none.
    pub fn column(&self, parameter: Option<usize>, c: &[f64], out: &mut [f64]) {
        match self {
            Self::Moving { factor, columns } => {
                multiply::<1>(factor, c, out);
                let own = parameter.map_or([0.0; 3], |k| columns[k]);
                for (out, own) in out[3..].iter_mut().zip(own) { *out += own; }
            }
            Self::Elements { factor, columns } => {
                let own = parameter.map_or([0.0; 6], |k| columns[k]);
                for ((out, row), own) in out.iter_mut().zip(*factor).zip(own) { *out = dot(row, c) + own; }
            }
        }
    }
}

/// What the edge of a shadow does to matrices: the change of the acceleration there, and how much sooner it comes for a change of position or velocity.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Jump { pub acceleration: [f64; 3], pub sooner: [f64; 6] }

impl Jump {
    /// Changes a matrix of so many columns.
    pub fn change(&self, m: &mut [f64], width: usize) {
        let old = m.to_vec();
        let [x, y, z] = self.acceleration;
        // the rows of the position do not change, but negative zeros become positive there, and what is no number spreads
        for (i, a) in [0.0, 0.0, 0.0, x, y, z].iter().enumerate() {
            for j in 0..width { m[i * width + j] += (0..6).fold(0.0, |sum, k| sum + a * self.sooner[k] * old[k * width + j]); }
        }
    }
}
