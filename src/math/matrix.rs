//! Six by six matrices, with the rounding of Hipparchus' `RealMatrix`.
use std::array::from_fn;

pub type Matrix6 = [[f64; 6]; 6];

pub const IDENTITY: Matrix6 = {
    let mut m = [[0.0; 6]; 6];
    let mut i = 0;
    while i < 6 { m[i][i] = 1.0; i += 1; }
    m
};

/// a b
pub fn multiply(a: &Matrix6, b: &Matrix6) -> Matrix6 { a.map(|row| from_fn(|j| (0..6).fold(0.0, |sum, k| sum + row[k] * b[k][j]))) }

/// a c a^T: a covariance after a change of variables with derivatives `a`.
pub fn transform_covariance(a: &Matrix6, c: &Matrix6) -> Matrix6 {
    let half: Matrix6 = c.map(|row| from_fn(|j| (0..6).fold(0.0, |sum, k| sum + row[k] * a[j][k])));
    multiply(a, &half)
}

/// Inverse by a QR decomposition; `None` if a diagonal element of R is not larger than `threshold`.
pub fn inverse(m: &Matrix6, threshold: f64) -> Option<Matrix6> {
    // columns, turned into Householder vectors with the upper triangle of R before them
    let mut q: Matrix6 = from_fn(|j| from_fn(|i| m[i][j]));
    let mut diagonal = [0.0; 6];
    for k in 0..6 {
        let norm = q[k][k..].iter().fold(0.0, |sum, c| sum + c * c).sqrt();
        let a = if q[k][k] > 0.0 { -norm } else { norm };
        diagonal[k] = a;
        if a == 0.0 { continue; }
        q[k][k] -= a;
        let v = q[k];
        for column in &mut q[k + 1..] {
            let alpha = (k..6).fold(0.0, |sum, i| sum - column[i] * v[i]) / (a * v[k]);
            for i in k..6 { column[i] -= alpha * v[i]; }
        }
    }
    if diagonal.iter().any(|d| d.abs() <= threshold) { return None; }
    let mut y = IDENTITY;
    for (k, v) in q.iter().enumerate() {
        let factor = 1.0 / (diagonal[k] * v[k]);
        let alpha: [f64; 6] = from_fn(|j| (k..6).fold(0.0, |sum, i| sum + v[i] * y[i][j]) * factor);
        for i in k..6 { for j in 0..6 { y[i][j] += alpha[j] * v[i]; } }
    }
    for k in (0..6).rev() {
        let factor = 1.0 / diagonal[k];
        y[k] = y[k].map(|c| c * factor);
        let row = y[k];
        for i in 0..k { for j in 0..6 { y[i][j] -= row[j] * q[k][i]; } }
    }
    Some(y)
}

/// Solves q x = y by Householder reflections; `None` if a column depends on the others.
/// With fewer equations than unknowns, the last unknowns are 0.
pub(crate) fn least_squares<const N: usize>(mut q: [impl AsMut<[f64]> + AsRef<[f64]>; N], mut y: impl AsMut<[f64]>, threshold: f64) -> Option<[f64; N]> {
    let y = y.as_mut();
    let m = y.len();
    let known = N.min(m);
    let mut diagonal = [0.0; N];
    for k in 0..known {
        let (done, rest) = q.split_at_mut(k + 1);
        let v = done[k].as_mut();
        let norm = v[k..].iter().fold(0.0, |sum, c| sum + c * c).sqrt();
        let a = if v[k] > 0.0 { -norm } else { norm };
        diagonal[k] = a;
        if a == 0.0 { continue; }
        v[k] -= a;
        for column in rest {
            let column = column.as_mut();
            let alpha = (k..m).fold(0.0, |sum, i| sum - column[i] * v[i]) / (a * v[k]);
            for i in k..m { column[i] -= alpha * v[i]; }
        }
    }
    if diagonal[..known].iter().any(|d| d.abs() <= threshold) { return None; }
    for (k, v) in q.iter().enumerate().take(known) {
        let v = v.as_ref();
        let dot = (k..m).fold(0.0, |sum, i| sum + y[i] * v[i]) / (diagonal[k] * v[k]);
        for i in k..m { y[i] += dot * v[i]; }
    }
    for k in (0..known).rev() {
        y[k] /= diagonal[k];
        for i in 0..k { y[i] -= y[k] * q[k].as_ref()[i]; }
    }
    Some(std::array::from_fn(|i| if i < known { y[i] } else { 0.0 }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_undoes_a_matrix() {
        let m: Matrix6 = from_fn(|i| from_fn(|j| ((i * 7 + j * 3) % 11) as f64 + if i == j { 9.0 } else { 0.0 }));
        let product = multiply(&m, &inverse(&m, 0.0).unwrap());
        for (row, unit) in product.iter().zip(&IDENTITY) { for (x, y) in row.iter().zip(unit) { assert!((x - y).abs() < 1e-14); } }
        assert!(inverse(&[[1.0; 6]; 6], 1e-12).is_none());
    }
}
