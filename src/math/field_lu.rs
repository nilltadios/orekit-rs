//! Systems of linear equations of numbers with derivatives, as Hipparchus' `FieldLUDecomposition`.
use super::scalar::Scalar;
use std::array::from_fn;

/// A square matrix as the product of a lower and an upper triangular one, with its rows in another order.
pub struct FieldLu<T, const N: usize> { factors: [[T; N]; N], rows: [usize; N], even: bool }

impl<T: Scalar, const N: usize> FieldLu<T, N> {
    /// `None` for a singular matrix.
    pub fn new(mut m: [[T; N]; N]) -> Option<Self> {
        let mut rows = from_fn(|i| i);
        let mut even = true;
        let reduce = |m: &mut [[T; N]; N], row: usize, column: usize, n: usize| for i in 0..n { m[row][column] = m[row][column] - m[row][i] * m[i][column]; };
        for column in 0..N {
            for row in 0..column { reduce(&mut m, row, column, row); }
            let (mut largest, mut best) = (f64::NEG_INFINITY, column);
            for row in column..N {
                reduce(&mut m, row, column, column);
                let size = m[row][column].value().abs();
                if size > largest { (largest, best) = (size, row); }
            }
            if m[best][column].is_zero() { return None; }
            if best != column {
                m.swap(best, column);
                rows.swap(best, column);
                even = !even;
            }
            for row in column + 1..N { m[row][column] = m[row][column] / m[column][column]; }
        }
        Some(Self { factors: m, rows, even })
    }

    pub fn determinant(&self) -> T {
        let mut d = if self.even { T::ONE } else { T::ZERO - T::ONE };
        for i in 0..N { d = d * self.factors[i][i]; }
        d
    }

    pub fn solve(&self, b: [T; N]) -> [T; N] {
        let mut x = self.rows.map(|row| b[row]);
        for column in 0..N { for i in column + 1..N { x[i] = x[i] - x[column] * self.factors[i][column]; } }
        for column in (0..N).rev() {
            x[column] = x[column] / self.factors[column][column];
            for i in 0..column { x[i] = x[i] - x[column] * self.factors[i][column]; }
        }
        x
    }

    pub fn inverse(&self) -> [[T; N]; N] {
        let columns: [[T; N]; N] = from_fn(|j| self.solve(from_fn(|i| if i == j { T::ONE } else { T::ZERO })));
        from_fn(|i| from_fn(|j| columns[j][i]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    /// The numbers are those of Hipparchus. The matrices of the methods for collisions are diagonal, so their rows are never exchanged.
    #[test]
    fn the_sign_of_a_determinant_after_exchanged_rows() {
        let v = [[0.1, 0.7, -0.3], [0.9, 0.2, 0.4], [-0.5, 1.1, 0.6]];
        let m: [[Gradient<1>; 3]; 3] = from_fn(|i| from_fn(|j| Gradient { v: v[i][j], d: [0.1 * (i as f64 + 1.0) - 0.03 * j as f64] }));
        for (rows, sign) in [([0, 1, 2], -1.0), ([1, 0, 2], 1.0), ([1, 2, 0], -1.0)] {
            let d = FieldLu::new(rows.map(|i| m[i])).unwrap().determinant();
            assert_eq!((d.v, d.d[0]), (sign * 0.877, sign * 0.39799999999999996), "{rows:?}");
        }
    }
}
