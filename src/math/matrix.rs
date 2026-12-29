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

pub(crate) fn identity(n: usize) -> Vec<Vec<f64>> { (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect() }

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 { a.iter().zip(b).fold(0.0, |sum, (a, b)| sum + a * b) }

/// The same, rounded as in the products of Hipparchus' `BlockRealMatrix`.
pub(crate) fn dot_by_four(a: &[f64], b: &[f64]) -> f64 {
    let fours = a.chunks_exact(4).zip(b.chunks_exact(4)).fold(0.0, |sum, (a, b)| sum + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]));
    (a.len() / 4 * 4..a.len()).fold(fours, |sum, k| sum + a[k] * b[k])
}

/// The same for longer rows, which `BlockRealMatrix` cuts into pieces.
pub(crate) fn dot_in_blocks(a: &[f64], b: &[f64]) -> f64 { in_pieces(a, b, dot_by_four) }

/// As in the products of a `BlockRealMatrix` and one of another kind.
pub(crate) fn dot_in_pieces(a: &[f64], b: &[f64]) -> f64 { in_pieces(a, b, dot) }

fn in_pieces(a: &[f64], b: &[f64], dot: fn(&[f64], &[f64]) -> f64) -> f64 { a.chunks(52).zip(b.chunks(52)).fold(0.0, |sum, (a, b)| sum + dot(a, b)) }

pub(crate) fn transposed(a: &[Vec<f64>]) -> Vec<Vec<f64>> { (0..a[0].len()).map(|j| a.iter().map(|row| row[j]).collect()).collect() }

/// a b
pub(crate) fn product(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> { by_transposed(a, &transposed(b), dot) }

/// a b^T, whose elements are found by `dot`.
pub(crate) fn by_transposed(a: &[Vec<f64>], b: &[Vec<f64>], dot: fn(&[f64], &[f64]) -> f64) -> Vec<Vec<f64>> {
    a.iter().map(|a| b.iter().map(|b| dot(a, b)).collect()).collect()
}

/// Inverse by a QR decomposition; `None` if a diagonal element of R is as small as `threshold`. Like Hipparchus, it goes on with elements that are not numbers.
pub fn inverse(m: &Matrix6, threshold: f64) -> Option<Matrix6> {
    let (mut q, mut y, mut diagonal): (Matrix6, _, _) = (from_fn(|j| from_fn(|i| m[i][j])), IDENTITY, [0.0; 6]);
    reflect(&mut q, &mut diagonal);
    if diagonal.iter().any(|d| d.abs() <= threshold) { return None; }
    substitute(&q, &diagonal, &mut y);
    Some(y)
}

/// The same as Hipparchus has it, which goes on with what is not a number: `None` only if a diagonal element of R is 0.
pub(crate) fn inverse_of_any(m: &Matrix6) -> Option<Matrix6> {
    let (mut q, mut y, mut diagonal): (Matrix6, _, _) = (from_fn(|j| from_fn(|i| m[i][j])), IDENTITY, [0.0; 6]);
    decompose(&mut q, &mut diagonal, 0.0);
    if diagonal.contains(&0.0) { return None; }
    substitute(&q, &diagonal, &mut y);
    Some(y)
}

/// Turns `y` into the solution `x` of a x = y, for a square matrix given by its columns `q`, which are overwritten. False if a diagonal
/// element of R is not larger than `threshold`.
pub(crate) fn solve(q: &mut [impl AsMut<[f64]> + AsRef<[f64]>], y: &mut [impl AsMut<[f64]> + AsRef<[f64]>], threshold: f64) -> bool {
    let mut diagonal = vec![0.0; q.len()];
    if !decompose(q, &mut diagonal, threshold) { return false; }
    substitute(q, &diagonal, y);
    true
}

/// The same as Hipparchus has it, which goes on with what is not a number.
pub(crate) fn solve_any(q: &mut [impl AsMut<[f64]> + AsRef<[f64]>], y: &mut [impl AsMut<[f64]> + AsRef<[f64]>], threshold: f64) -> bool {
    let mut diagonal = vec![0.0; q.len()];
    decompose(q, &mut diagonal, threshold);
    if diagonal.iter().any(|d| d.abs() <= threshold) { return false; }
    substitute(q, &diagonal, y);
    true
}

/// The solution from a decomposition.
#[inline]
fn substitute(q: &[impl AsRef<[f64]>], diagonal: &[f64], y: &mut [impl AsMut<[f64]> + AsRef<[f64]>]) {
    let (n, width) = (q.len(), y[0].as_ref().len());
    for (k, v) in q.iter().enumerate() {
        let v = v.as_ref();
        let factor = 1.0 / (diagonal[k] * v[k]);
        for j in 0..width {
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
}

/// Turns `y` into the solution `x` of a x = y by an LU decomposition, for a square matrix given by its rows, which are overwritten. False if the
/// solution is not finite; Hipparchus would return it all the same.
pub(crate) fn solve_by_lu(a: &mut [Vec<f64>], y: &mut [f64]) -> bool {
    let n = a.len();
    for col in 0..n {
        let mut best = (col, f64::NEG_INFINITY);
        for row in 0..n {
            a[row][col] = (0..row.min(col)).fold(a[row][col], |sum, i| sum - a[row][i] * a[i][col]);
            if row >= col && a[row][col].abs() > best.1 { best = (row, a[row][col].abs()); }
        }
        a.swap(col, best.0);
        y.swap(col, best.0);
        let pivot = a[col][col];
        for row in &mut a[col + 1..] { row[col] /= pivot; }
    }
    for col in 0..n { for i in col + 1..n { y[i] -= y[col] * a[i][col]; } }
    for col in (0..n).rev() {
        y[col] /= a[col][col];
        for i in 0..col { y[i] -= y[col] * a[i][col]; }
    }
    y.iter().all(|c| c.is_finite())
}

/// Turns columns into Householder vectors with the upper triangle of R before them. False if one depends on the others.
pub(crate) fn decompose(q: &mut [impl AsMut<[f64]>], diagonal: &mut [f64], threshold: f64) -> bool {
    reflect(q, diagonal);
    diagonal.iter().all(|d| d.abs() > threshold)
}

fn reflect(q: &mut [impl AsMut<[f64]>], diagonal: &mut [f64]) {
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
