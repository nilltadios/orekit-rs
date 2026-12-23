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
    let (mut q, mut y): (Matrix6, _) = (from_fn(|j| from_fn(|i| m[i][j])), IDENTITY);
    invert(&mut q, &mut y, threshold).then_some(y)
}

/// The same for a matrix of any size, given by its columns, which are overwritten. `y` starts as the identity.
pub(crate) fn invert(q: &mut [impl AsMut<[f64]> + AsRef<[f64]>], y: &mut [impl AsMut<[f64]> + AsRef<[f64]>], threshold: f64) -> bool {
    let n = q.len();
    let mut diagonal = vec![0.0; n];
    if !decompose(q, &mut diagonal, threshold) { return false; }
    for (k, v) in q.iter().enumerate() {
        let v = v.as_ref();
        let factor = 1.0 / (diagonal[k] * v[k]);
        for j in 0..n {
            let alpha = (k..n).fold(0.0, |sum, i| sum + v[i] * y[i].as_ref()[j]) * factor;
            for i in k..n { y[i].as_mut()[j] += alpha * v[i]; }
        }
    }
    for k in (0..n).rev() {
        let factor = 1.0 / diagonal[k];
        let (above, row) = y.split_at_mut(k);
        let row = row[0].as_mut();
        for c in row.iter_mut() { *c *= factor; }
        for (above, r) in above.iter_mut().zip(q[k].as_ref()) { for (a, c) in above.as_mut().iter_mut().zip(&*row) { *a -= c * r; } }
    }
    true
}

/// Turns columns into Householder vectors with the upper triangle of R before them. False if one depends on the others.
fn decompose(q: &mut [impl AsMut<[f64]>], diagonal: &mut [f64], threshold: f64) -> bool {
    for (k, d) in diagonal.iter_mut().enumerate() {
        let (done, rest) = q.split_at_mut(k + 1);
        let v = done[k].as_mut();
        let norm = v[k..].iter().fold(0.0, |sum, c| sum + c * c).sqrt();
        let a = if v[k] > 0.0 { -norm } else { norm };
        *d = a;
        if a == 0.0 { continue; }
        v[k] -= a;
        for column in rest {
            let column = column.as_mut();
            let alpha = (k..v.len()).fold(0.0, |sum, i| sum - column[i] * v[i]) / (a * v[k]);
            for i in k..v.len() { column[i] -= alpha * v[i]; }
        }
    }
    diagonal.iter().all(|d| d.abs() > threshold)
}

/// Finds the `x` for which the columns `q` times `x` come closest to `y`. False if a column depends on the others.
/// With fewer equations than unknowns, the last unknowns are 0. Overwrites `q` and `y`.
pub(crate) fn least_squares(q: &mut [impl AsMut<[f64]> + AsRef<[f64]>], y: &mut [f64], x: &mut [f64], threshold: f64) -> bool {
    let known = q.len().min(y.len());
    let (x, unknown) = x.split_at_mut(known);
    unknown.fill(0.0);
    // `x` holds the diagonal at first
    if !decompose(q, x, threshold) { return false; }
    for (k, v) in q[..known].iter().enumerate() {
        let v = v.as_ref();
        let dot = (k..y.len()).fold(0.0, |sum, i| sum + y[i] * v[i]) / (x[k] * v[k]);
        for i in k..y.len() { y[i] += dot * v[i]; }
    }
    for k in (0..known).rev() {
        x[k] = y[k] / x[k];
        for i in 0..k { y[i] -= x[k] * q[k].as_ref()[i]; }
    }
    true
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
