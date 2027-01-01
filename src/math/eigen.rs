//! Eigenvalues and eigenvectors of a matrix that need not be symmetric: the same steps as Hipparchus' `EigenDecompositionNonSymmetric`, by way
//! of its `HessenbergTransformer` and `SchurTransformer`.
use super::fast::max;

/// The relative size at which Hipparchus takes a number as zero here by default.
pub const EPSILON: f64 = 1e-12;
/// `Precision.EPSILON`
const HALF_ULP: f64 = f64::EPSILON / 2.0;
const MOST_ITERATIONS: u32 = 100;

type Square<const N: usize> = [[f64; N]; N];

/// Real and imaginary part.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Complex { pub re: f64, pub im: f64 }

/// Pairs of conjugate eigenvalues follow each other, the one with the positive imaginary part first.
#[derive(Clone, Debug, PartialEq)]
pub struct Eigen<const N: usize> { pub values: [Complex; N], pub vectors: [[Complex; N]; N] }

/// Whether it is zero or the closest number to it.
fn vanishes(x: f64) -> bool { x.abs() <= f64::from_bits(1) }

/// The sign of a number, zero for one no larger than `tolerance`.
fn sign(x: f64, tolerance: f64) -> i32 { if vanishes(x) || x.abs() <= tolerance { 0 } else if x < 0.0 { -1 } else { 1 } }

fn divide(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    if a.is_nan() || b.is_nan() || c.is_nan() || d.is_nan() || c == 0.0 && d == 0.0 { return (f64::NAN, f64::NAN); }
    if (c.is_infinite() || d.is_infinite()) && !(a.is_infinite() || b.is_infinite()) { return (0.0, 0.0); }
    if c.abs() < d.abs() {
        let q = c / d;
        let size = c * q + d;
        ((a * q + b) / size, (b * q - a) / size)
    } else {
        let q = d / c;
        let size = d * q + c;
        ((b * q + a) / size, (b - a * q) / size)
    }
}

/// Decomposes `matrix`; `epsilon` is the relative size at which a number counts as zero. `None` for a matrix of zeros or without convergence.
pub fn decompose<const N: usize>(matrix: &Square<N>, epsilon: f64) -> Option<Eigen<N>> {
    let (mut t, mut p) = hessenberg(matrix);
    schur(&mut t, &mut p, epsilon)?;
    let norm = (0..N).fold(0.0, |largest, j| max(largest, matrix.iter().fold(0.0, |sum, row| sum + row[j].abs())));
    let mut values = [Complex { re: 0.0, im: 0.0 }; N];
    let mut i = 0;
    while i < N {
        if i == N - 1 || sign(t[i + 1][i], norm * epsilon) == 0 {
            values[i].re = t[i][i];
            i += 1;
        } else {
            let x = t[i + 1][i + 1];
            let half = 0.5 * (t[i][i] - x);
            let z = (half * half + t[i + 1][i] * t[i][i + 1]).abs().sqrt();
            (values[i], values[i + 1]) = (Complex { re: x + half, im: z }, Complex { re: x + half, im: -z });
            i += 2;
        }
    }
    substitute(&mut t, &values, epsilon)?;
    for j in (0..N).rev() { for row in &mut p { row[j] = (0..=j).fold(0.0, |sum, k| sum + row[k] * t[k][j]); } }
    let vectors = std::array::from_fn(|i| std::array::from_fn(|j| match sign(values[i].im, epsilon) {
        1 => Complex { re: p[j][i], im: p[j][i + 1] },
        -1 => Complex { re: p[j][i - 1], im: -p[j][i] },
        _ => Complex { re: p[j][i], im: 0.0 },
    }));
    Some(Eigen { values, vectors })
}

/// A matrix that is zero below its second diagonal, and the orthogonal one that leads to it.
fn hessenberg<const N: usize>(matrix: &Square<N>) -> (Square<N>, Square<N>) {
    let (mut h, mut u) = (*matrix, [0.0; N]);
    for m in 1..N - 1 {
        let scale = (m..N).fold(0.0, |sum, i| sum + h[i][m - 1].abs());
        if vanishes(scale) { continue; }
        let mut square = 0.0;
        for i in (m..N).rev() {
            u[i] = h[i][m - 1] / scale;
            square += u[i] * u[i];
        }
        let g = if u[m] > 0.0 { -square.sqrt() } else { square.sqrt() };
        square -= u[m] * g;
        u[m] -= g;
        for j in m..N {
            let f = (m..N).rev().fold(0.0, |f, i| f + u[i] * h[i][j]) / square;
            for i in m..N { h[i][j] -= f * u[i]; }
        }
        for row in &mut h {
            let f = (m..N).rev().fold(0.0, |f, j| f + u[j] * row[j]) / square;
            for j in m..N { row[j] -= f * u[j]; }
        }
        u[m] *= scale;
        h[m][m - 1] = scale * g;
    }
    let mut p = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
    for m in (1..N - 1).rev() {
        if h[m][m - 1] == 0.0 { continue; }
        for i in m + 1..N { u[i] = h[i][m - 1]; }
        for j in m..N {
            let g = (m..N).fold(0.0, |g, i| g + u[i] * p[i][j]) / u[m] / h[m][m - 1];
            for i in m..N { p[i][j] += g * u[i]; }
        }
    }
    for i in 2..N { h[i][..i - 1].fill(0.0); }
    (h, p)
}

/// Sum of the sizes of the elements above and next to the diagonal.
fn size<const N: usize>(t: &Square<N>) -> f64 { (0..N).fold(0.0, |sum, i| t[i][i.saturating_sub(1)..].iter().fold(sum, |sum, c| sum + c.abs())) }

#[derive(Default)]
struct Shift { x: f64, y: f64, w: f64, total: f64 }

/// Turns `t` into blocks of one or two on the diagonal with zeros below them.
fn schur<const N: usize>(t: &mut Square<N>, p: &mut Square<N>, epsilon: f64) -> Option<()> {
    let norm = size(t);
    let (mut shift, mut iteration, mut left) = (Shift::default(), 0, N);
    while left > 0 {
        let last = left - 1;
        let first = (1..=last).rev().find(|&l| {
            let s = t[l - 1][l - 1].abs() + t[l][l].abs();
            t[l][l - 1].abs() < epsilon * if s == 0.0 { norm } else { s }
        }).unwrap_or(0);
        if first == last {
            t[last][last] += shift.total;
            (left, iteration) = (left - 1, 0);
        } else if first + 1 == last {
            split(t, p, last, shift.total);
            (left, iteration) = (left - 2, 0);
        } else {
            shift.renew(t, last, iteration);
            iteration += 1;
            if iteration > MOST_ITERATIONS { return None; }
            step(t, p, first, last, &mut shift, epsilon, norm);
        }
    }
    Some(())
}

/// Separates two real eigenvalues.
fn split<const N: usize>(t: &mut Square<N>, vectors: &mut Square<N>, last: usize, shift: f64) {
    let a = last - 1;
    let half = (t[a][a] - t[last][last]) / 2.0;
    let square = half * half + t[last][a] * t[a][last];
    t[last][last] += shift;
    t[a][a] += shift;
    // also skips what is not a number
    if square.is_nan() || square < 0.0 { return; }
    let root = square.abs().sqrt();
    let z = if half >= 0.0 { half + root } else { half - root };
    let x = t[last][a];
    let s = x.abs() + z.abs();
    let (p, q) = (x / s, z / s);
    let r = (p * p + q * q).sqrt();
    let (p, q) = (p / r, q / r);
    for j in a..N { (t[a][j], t[last][j]) = (q * t[a][j] + p * t[last][j], q * t[last][j] - p * t[a][j]); }
    for row in t[..=last].iter_mut().chain(vectors) { (row[a], row[last]) = (q * row[a] + p * row[last], q * row[last] - p * row[a]); }
}

impl Shift {
    fn renew<const N: usize>(&mut self, t: &mut Square<N>, last: usize, iteration: u32) {
        (self.x, self.y, self.w) = (t[last][last], t[last - 1][last - 1], t[last][last - 1] * t[last - 1][last]);
        // exceptional shifts by Wilkinson and MATLAB
        if iteration == 10 {
            self.total += self.x;
            for i in 0..=last { t[i][i] -= self.x; }
            let s = t[last][last - 1].abs() + t[last - 1][last - 2].abs();
            (self.x, self.y, self.w) = (0.75 * s, 0.75 * s, -0.4375 * s * s);
        }
        if iteration == 30 {
            let half = (self.y - self.x) / 2.0;
            let s = half * half + self.w;
            if s > 0.0 {
                let root = if self.y < self.x { -s.sqrt() } else { s.sqrt() };
                let s = self.x - self.w / (half + root);
                for i in 0..=last { t[i][i] -= s; }
                self.total += s;
                (self.x, self.y, self.w) = (0.964, 0.964, 0.964);
            }
        }
    }
}

/// One double QR step.
fn step<const N: usize>(t: &mut Square<N>, vectors: &mut Square<N>, first: usize, last: usize, shift: &mut Shift, epsilon: f64, norm: f64) {
    // two small elements in a row below the diagonal
    let mut m = last - 2;
    let (mut p, mut q, mut r) = loop {
        let z = t[m][m];
        let (r, s) = (shift.x - z, shift.y - z);
        let start = ((r * s - shift.w) / t[m + 1][m] + t[m][m + 1], t[m + 1][m + 1] - z - r - s, t[m + 2][m + 1]);
        if m == first { break start; }
        let a = t[m][m - 1].abs() * (start.1.abs() + start.2.abs());
        let b = start.0.abs() * (t[m - 1][m - 1].abs() + z.abs() + t[m + 1][m + 1].abs());
        if a < epsilon * b { break start; }
        m -= 1;
    };
    for k in m..last {
        let more = k != last - 1;
        if k != m {
            (p, q, r) = (t[k][k - 1], t[k + 1][k - 1], if more { t[k + 2][k - 1] } else { 0.0 });
            shift.x = p.abs() + q.abs() + r.abs();
            if sign(shift.x, epsilon * norm) == 0 { continue; }
            (p, q, r) = (p / shift.x, q / shift.x, r / shift.x);
        }
        let size = (p * p + q * q + r * r).sqrt();
        let s = if p < 0.0 { -size } else { size };
        if s == 0.0 { continue; }
        if k != m { t[k][k - 1] = -s * shift.x; } else if first != m { t[k][k - 1] = -t[k][k - 1]; }
        p += s;
        (shift.x, shift.y) = (p / s, q / s);
        let z = r / s;
        q /= p;
        r /= p;
        for j in k..N {
            let mut f = t[k][j] + q * t[k + 1][j];
            if more {
                f += r * t[k + 2][j];
                t[k + 2][j] -= f * z;
            }
            t[k][j] -= f * shift.x;
            t[k + 1][j] -= f * shift.y;
        }
        for row in t[..=last.min(k + 3)].iter_mut().chain(&mut *vectors) {
            let mut f = shift.x * row[k] + shift.y * row[k + 1];
            if more {
                f += z * row[k + 2];
                row[k + 2] -= f * r;
            }
            row[k] -= f;
            row[k + 1] -= f * q;
        }
    }
    for i in m + 2..=last {
        t[i][i - 2] = 0.0;
        if i > m + 2 { t[i][i - 3] = 0.0; }
    }
}

/// Replaces the columns of `t` by its eigenvectors.
fn substitute<const N: usize>(t: &mut Square<N>, values: &[Complex; N], epsilon: f64) -> Option<()> {
    let norm = size(t);
    if norm == 0.0 { return None; }
    let (mut r, mut s, mut z) = (0.0, 0.0, 0.0);
    for idx in (0..N).rev() {
        let Complex { re: p, im: q } = values[idx];
        if vanishes(q) {
            let mut l = idx;
            t[idx][idx] = 1.0;
            for i in (0..idx).rev() {
                let w = t[i][i] - p;
                r = (l..=idx).fold(0.0, |r, j| r + t[i][j] * t[j][idx]);
                if sign(values[i].im, epsilon) < 0 { (z, s) = (w, r); continue; }
                l = i;
                if vanishes(values[i].im) { t[i][idx] = -r / if w != 0.0 { w } else { HALF_ULP * norm }; } else {
                    let (x, y, apart) = (t[i][i + 1], t[i + 1][i], values[i].re - p);
                    let c = (x * s - z * r) / (apart * apart + values[i].im * values[i].im);
                    t[i][idx] = c;
                    t[i + 1][idx] = if x.abs() > z.abs() { (-r - w * c) / x } else { (-s - y * c) / z };
                }
                let large = t[i][idx].abs();
                if (HALF_ULP * large) * large > 1.0 { for row in &mut t[i..=idx] { row[idx] /= large; } }
            }
        } else if q < 0.0 {
            let mut l = idx - 1;
            (t[l][l], t[l][idx]) = if t[idx][l].abs() > t[l][idx].abs() { (q / t[idx][l], -(t[idx][idx] - p) / t[idx][l]) } else { divide(0.0, -t[l][idx], t[l][l] - p, q) };
            (t[idx][idx - 1], t[idx][idx]) = (0.0, 1.0);
            for i in (0..idx - 1).rev() {
                let [ra, sa] = [idx - 1, idx].map(|c| (l..=idx).fold(0.0, |sum, j| sum + t[i][j] * t[j][c]));
                let w = t[i][i] - p;
                if sign(values[i].im, epsilon) < 0 { (z, r, s) = (w, ra, sa); continue; }
                l = i;
                if vanishes(values[i].im) { (t[i][idx - 1], t[i][idx]) = divide(-ra, -sa, w, q); } else {
                    let (x, y, apart) = (t[i][i + 1], t[i + 1][i], values[i].re - p);
                    let mut vr = apart * apart + values[i].im * values[i].im - q * q;
                    let vi = apart * 2.0 * q;
                    if vanishes(vr) && vanishes(vi) { vr = HALF_ULP * norm * (w.abs() + q.abs() + x.abs() + y.abs() + z.abs()); }
                    let (a, b) = divide(x * r - z * ra + q * sa, x * s - z * sa - q * ra, vr, vi);
                    (t[i][idx - 1], t[i][idx]) = (a, b);
                    (t[i + 1][idx - 1], t[i + 1][idx]) = if x.abs() > z.abs() + q.abs() {
                        ((-ra - w * a + q * b) / x, (-sa - w * b - q * a) / x)
                    } else { divide(-r - y * a, -s - y * b, z, q) };
                }
                let large = max(t[i][idx - 1].abs(), t[i][idx].abs());
                if (HALF_ULP * large) * large > 1.0 { for row in &mut t[i..=idx] { row[idx - 1] /= large; row[idx] /= large; } }
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vectors_keep_their_direction() {
        let m: Square<6> = std::array::from_fn(|i| std::array::from_fn(|j| ((i * 7 + j * 5 + i * j) % 13) as f64 - 6.0));
        let Eigen { values, vectors } = decompose(&m, EPSILON).unwrap();
        assert!(values.iter().any(|v| v.im != 0.0) && values.iter().any(|v| v.im == 0.0));
        for (l, v) in values.iter().zip(&vectors) {
            for (row, v_i) in m.iter().zip(v) {
                let (re, im) = row.iter().zip(v).fold((0.0, 0.0), |(re, im), (a, v)| (re + a * v.re, im + a * v.im));
                assert!((re - (l.re * v_i.re - l.im * v_i.im)).abs() < 1e-10 && (im - (l.re * v_i.im + l.im * v_i.re)).abs() < 1e-10);
            }
        }
        assert!(decompose(&[[0.0; 6]; 6], EPSILON).is_none());
    }

    #[test]
    fn the_smallest_number_vanishes() { assert_eq!([0.0, f64::from_bits(1), -f64::from_bits(1), f64::from_bits(2)].map(vanishes), [true, true, true, false]); }
}
