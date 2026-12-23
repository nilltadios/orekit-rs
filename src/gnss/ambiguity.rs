//! Integer numbers of cycles in carrier phases, from their estimates as real numbers and the covariance of those: Orekit's `LambdaMethod`,
//! `ModifiedLambdaMethod`, `IntegerBootstrapping`, and `AmbiguitySolver` with the ratio test.
//!
//! As in Orekit, of several candidates at the same distance only one is given (NEW-1), the LAMBDA method can miss the second best candidate
//! (NEW-2), and the probabilities of bootstrapping are those of the inverse covariance (NEW-3). A covariance that is not positive definite is
//! refused, where Orekit gives numbers without meaning or never returns (NEW-4).
use crate::math::fast::{pow, powi, rint};
use crate::math::matrix::{decompose, identity, solve as solve_linear};
use crate::math::special::erf;
use std::cmp::Ordering;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Method {
    Lambda,
    ModifiedLambda,
    /// Rounds one after the other. Gives one candidate, if its probability of success is larger than this, with that as its distance.
    Bootstrapping(f64),
}

/// Integers, and the square of their distance from the estimates in the metric of the inverse covariance.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate { pub integers: Vec<i64>, pub distance: f64 }

/// Finds up to `count` candidates, the closest first. `None` if the covariance is not positive definite or something is not finite, and
/// where Orekit fails: without ambiguities, or for the modified method if one candidate for one ambiguity is wanted.
pub fn candidates(method: Method, count: usize, estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Option<Vec<Candidate>> {
    if count == 0 || estimates.is_empty() || method == Method::ModifiedLambda && count == 1 && estimates.len() == 1 { return None; }
    let mut p = Problem::new(estimates, covariance);
    if method == Method::ModifiedLambda { p.decompose_sorted(); } else { p.decompose(); }
    let sound = |x: &[f64]| x.iter().all(|x| x.is_finite());
    if !p.diagonal.iter().all(|&d| d > 0.0) || !sound(&p.diagonal) || !sound(&p.low) || !sound(estimates) { return None; }
    let mut found = match method {
        Method::ModifiedLambda => { p.reduce_lazily(); p.search_modified(count) }
        Method::Lambda => { p.reduce(); p.invert(); p.search(count) }
        Method::Bootstrapping(least) => { p.reduce(); p.invert(); p.round_in_turn(least)? }
    };
    for c in &mut found { c.integers = p.original(&c.integers); }
    Some(found)
}

/// Why ambiguities cannot be fixed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Failure {
    /// See [`candidates`].
    NoCandidates,
    /// The covariance is singular or too small: some 1e-10 squared cycles.
    Singular,
}

/// The integers to fix ambiguities at, if the squared distance of the best candidate is at most `ratio` times that of the second. The covariance
/// is that of the ambiguities alone; with other parameters in it Orekit fails (NEW-5).
pub fn fix(method: Method, ratio: f64, estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Result<Option<Vec<i64>>, Failure> {
    let mut found = candidates(method, 2, estimates, &covariance).ok_or(Failure::NoCandidates)?;
    // not the same as larger, if both are zero
    if found.len() < 2 || !(found[0].distance / found[1].distance <= ratio) { return Ok(None); }
    let n = estimates.len();
    let mut columns: Vec<Vec<f64>> = (0..n).map(|j| (0..n).map(|i| covariance(i.max(j), i.min(j))).collect()).collect();
    if !decompose(&mut columns, &mut vec![0.0; n], SINGULAR) { return Err(Failure::Singular); }
    Ok(Some(found.swap_remove(0).integers))
}

const SINGULAR: f64 = 1.0e-10;

/// Order of Java's numbers: all NaN are alike and larger than the rest.
fn compare(a: f64, b: f64) -> Ordering { a.is_nan().cmp(&b.is_nan()).then(if a.is_nan() { Ordering::Equal } else { a.total_cmp(&b) }) }

/// Adds a candidate unless there is one at the same distance.
fn add(found: &mut Vec<Candidate>, integers: &[i64], distance: f64) {
    if let Err(at) = found.binary_search_by(|c| compare(c.distance, distance)) { found.insert(at, Candidate { integers: integers.to_vec(), distance }); }
}

/// Place of an element below the diagonal.
fn at(row: usize, column: usize) -> usize { row * (row - 1) / 2 + column }

/// The estimates after a change to other integers that depend less on each other, with the covariance L^T D L of these.
struct Problem {
    n: usize,
    estimates: Vec<f64>,
    low: Vec<f64>,
    diagonal: Vec<f64>,
    /// Rows of the matrix that leads back.
    back: Vec<i32>,
}

impl Problem {
    fn new(estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Self {
        let n = estimates.len();
        let mut back = vec![0; n * n];
        for i in 0..n { back[i * (n + 1)] = 1; }
        Self { n, estimates: estimates.to_vec(), low: (1..n).flat_map(|i| (0..i).map(move |j| (i, j))).map(|(i, j)| covariance(i, j)).collect(),
            diagonal: (0..n).map(|i| covariance(i, i)).collect(), back }
    }

    fn decompose(&mut self) {
        let (low, diagonal) = (&mut self.low, &mut self.diagonal);
        for k in (0..self.n).rev() {
            let inverse = 1.0 / diagonal[k];
            for i in 0..k {
                let l = low[at(k, i)];
                for j in 0..i { low[at(i, j)] -= l * low[at(k, j)] * inverse; }
                diagonal[i] -= l * l * inverse;
            }
            for j in 0..k { low[at(k, j)] *= inverse; }
        }
    }

    /// The same after putting the ambiguities in an order in which the smallest variances come last.
    fn decompose_sorted(&mut self) {
        let n = self.n;
        let (low, diagonal) = (&mut self.low, &mut self.diagonal);
        let mut order: Vec<usize> = (0..n).collect();
        for k in (0..n).rev() {
            let least = (1..=k).fold(0, |q, i| if diagonal[q] > diagonal[i] { i } else { q });
            if least < k {
                for j in 0..least { low.swap(at(k, j), at(least, j)); }
                for j in least + 1..k { low.swap(at(k, j), at(j, least)); }
                for i in k + 1..n { low.swap(at(i, k), at(i, least)); }
                diagonal.swap(k, least);
                order.swap(k, least);
                self.estimates.swap(k, least);
            }
            let d = diagonal[k];
            for j in 0..k { low[at(k, j)] /= d; }
            for i in 0..k {
                let l = low[at(k, i)];
                for j in 0..i { low[at(i, j)] -= l * low[at(k, j)] * d; }
                diagonal[i] -= l * l * d;
            }
        }
        self.back.fill(0);
        for (j, o) in order.into_iter().enumerate() { self.back[j * n + o] = 1; }
    }

    /// Takes whole multiples of one ambiguity from another.
    fn subtract(&mut self, row: usize, column: usize) {
        let n = self.n;
        let times = rint(self.low[at(row, column)]) as i32;
        if times == 0 { return; }
        let t = times as f64;
        self.low[at(row, column)] -= t;
        for i in row + 1..n { self.low[at(i, column)] -= t * self.low[at(i, row)]; }
        for i in 0..n { self.back[row * n + i] = self.back[row * n + i].wrapping_add(times.wrapping_mul(self.back[column * n + i])); }
        self.estimates[column] -= t * self.estimates[row];
    }

    /// Exchanges an ambiguity with the next one, whose variance becomes `delta`.
    fn exchange(&mut self, k: usize, delta: f64) {
        let n = self.n;
        let l = self.low[at(k + 1, k)];
        let eta = self.diagonal[k] / delta;
        let lambda = self.diagonal[k + 1] * l / delta;
        self.diagonal[k] = eta * self.diagonal[k + 1];
        self.diagonal[k + 1] = delta;
        for j in 0..k {
            let (a, b) = (self.low[at(k, j)], self.low[at(k + 1, j)]);
            self.low[at(k, j)] = b - l * a;
            self.low[at(k + 1, j)] = lambda * b + eta * a;
        }
        self.low[at(k + 1, k)] = lambda;
        for i in k + 2..n { self.low.swap(at(i, k), at(i, k + 1)); }
        for i in 0..n { self.back.swap(k * n + i, (k + 1) * n + i); }
        self.estimates.swap(k, k + 1);
    }

    fn reduce(&mut self) {
        let n = self.n;
        // both counted from 1, so that 0 is the end
        let (mut reduced, mut k) = (n - 1, n - 1);
        while k > 0 {
            if k <= reduced { for i in k..n { self.subtract(i, k - 1); } }
            let l = self.low[at(k, k - 1)];
            let delta = self.diagonal[k - 1] + l * l * self.diagonal[k];
            if delta < self.diagonal[k] {
                self.exchange(k - 1, delta);
                (reduced, k) = (k, n - 1);
            } else { k -= 1; }
        }
    }

    /// Only subtracts where an exchange follows.
    fn reduce_lazily(&mut self) {
        let n = self.n;
        let mut k = n - 1;
        while k > 0 {
            let mut l = self.low[at(k, k - 1)];
            let times = rint(l);
            if times.abs() > 1e-9 { l -= times; }
            let delta = self.diagonal[k - 1] + l * l * self.diagonal[k];
            if delta < self.diagonal[k] {
                self.subtract(k, k - 1);
                if times > 0.0 { for i in k + 1..n { self.subtract(i, k - 1); } }
                self.exchange(k - 1, delta);
                if k < n - 1 { k += 1; }
            } else { k -= 1; }
        }
    }

    /// From the covariance to its inverse.
    fn invert(&mut self) {
        self.diagonal[0] = 1.0 / self.diagonal[0];
        for k in 1..self.n {
            let row = self.low[at(k, 0)..at(k, 0) + k].to_vec();
            for j in 0..k { self.low[at(k, j)] = -(j + 1..k).fold(row[j], |sum, l| sum + row[l] * self.low[at(l, j)]); }
            self.diagonal[k] = 1.0 / self.diagonal[k];
        }
    }

    /// An estimate, given the offsets of the integers chosen for those after it.
    fn conditional(&self, i: usize, offsets: &[f64]) -> f64 { (i + 1..self.n).fold(self.estimates[i], |sum, j| sum - self.low[at(j, i)] * offsets[j]) }

    fn distance(&self, integers: &[i64], offsets: &mut [f64]) -> f64 {
        (0..self.n).rev().fold(0.0, |sum, i| {
            offsets[i] = integers[i] as f64 - self.estimates[i];
            let d = integers[i] as f64 - self.conditional(i, offsets);
            sum + self.diagonal[i] * d * d
        })
    }

    /// A squared radius within which there are at least `count` candidates.
    fn first_radius(&self, count: usize) -> f64 {
        let mut samplers: Vec<Sampler> = self.estimates.iter().map(|&e| Sampler::new(e, 0.0)).collect();
        let mut integers: Vec<i64> = samplers.iter().map(|s| s.current).collect();
        let mut offsets = vec![0.0; self.n];
        let mut distances = vec![self.distance(&integers, &mut offsets)];
        while distances.len() < count {
            for i in 0..self.n.min(count - distances.len()) {
                let saved = integers[i];
                samplers[i].advance();
                integers[i] = samplers[i].current;
                let d = self.distance(&integers, &mut offsets);
                if let Err(at) = distances.binary_search_by(|&x| compare(x, d)) { distances.insert(at, d); }
                integers[i] = saved;
            }
        }
        distances[count - 1] * 1.1
    }

    fn search(&self, count: usize) -> Vec<Candidate> {
        let (n, d) = (self.n, &self.diagonal);
        let mut found = Vec::new();
        let mut integers = vec![0; n];
        let (mut offsets, mut left, mut right) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut samplers: Vec<Option<Sampler>> = vec![None; n];
        let mut radius = self.first_radius(count);
        right[n - 1] = radius / d[n - 1];
        // the place after the one to look at
        let mut level = n;
        while level <= n {
            if level == 0 {
                let distance = radius - d[0] * (right[0] - left[0]);
                add(&mut found, &integers, distance);
                if found.len() >= count {
                    // this forgets that others may lie between it and the best ones (NEW-2)
                    radius = distance;
                    right[n - 1] = radius / d[n - 1];
                    for i in (1..n).rev() { right[i - 1] = d[i] / d[i - 1] * (right[i] - left[i]); }
                    for (s, r) in samplers.iter_mut().zip(&right) { if let Some(s) = s { s.limit(r.sqrt()); } }
                    found.truncate(count);
                }
                level += 1;
                continue;
            }
            let i = level - 1;
            match &mut samplers[i] {
                Some(s) => s.advance(),
                none => *none = Some(Sampler::new(self.conditional(i, &offsets), right[i].sqrt())),
            }
            match samplers[i] {
                Some(s) if s.in_range() => {
                    integers[i] = s.current;
                    offsets[i] = s.current as f64 - self.estimates[i];
                    let delta = s.current as f64 - s.middle;
                    left[i] = delta * delta;
                    if i > 0 { right[i - 1] = d[i] / d[i - 1] * (right[i] - left[i]); }
                    level -= 1;
                }
                _ => { samplers[i] = None; level += 1; }
            }
        }
        found
    }

    /// The search of X.-W. Chang, X. Yang and T. Zhou, 2005.
    fn search_modified(&self, count: usize) -> Vec<Candidate> {
        let n = self.n;
        let sign = |a: f64| if a <= 0.0 { -1.0 } else { 1.0 };
        let mut found: Vec<Candidate> = Vec::new();
        let (mut z, mut middle, mut y, mut step) = (vec![0i64; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut path, mut before) = (vec![n - 1; n], vec![0.0; n]);
        // sums of earlier terms of the conditional estimates
        let mut sums = vec![0.0; n * (n - 1) / 2];
        let (mut limit, mut seen, mut upper) = (f64::INFINITY, 0, 0);
        let lowest = (count == 1) as usize;

        let mut k = n - 1;
        middle[k] = self.estimates[k];
        z[k] = rint(middle[k]) as i64;
        y[k] = middle[k] - z[k] as f64;
        step[k] = sign(y[k]);
        // the next integer on the other side
        let next = |k: usize, z: &mut [i64], y: &mut [f64], step: &mut [f64], middle: &[f64]| {
            z[k] = z[k].wrapping_add(step[k] as i64);
            y[k] = middle[k] - z[k] as f64;
            step[k] = -step[k] - sign(step[k]);
        };
        loop {
            for p in path.iter_mut().take(k).skip(upper) { *p = k; }
            for p in path[..upper].iter_mut().rev() { if *p < k { *p = k; } else { break; } }
            let mut distance = before[k] + y[k] * y[k] / self.diagonal[k];
            while distance < limit {
                if k != 0 {
                    k -= 1;
                    before[k] = distance;
                    let mut sum = 0.0;
                    for j in (k + 1..=path[k]).rev() {
                        sum = sums[at(j, k)] - y[j] * self.low[at(j, k)];
                        if j - 1 != k { sums[at(j - 1, k)] = sum; }
                    }
                    middle[k] = self.estimates[k] + sum;
                    z[k] = rint(middle[k]) as i64;
                    y[k] = middle[k] - z[k] as f64;
                    step[k] = sign(y[k]);
                } else {
                    if seen >= count { found.pop(); }
                    add(&mut found, &z, distance);
                    seen += 1;
                    if seen >= count { limit = found[found.len() - 1].distance; }
                    k = lowest;
                    next(k, &mut z, &mut y, &mut step, &middle);
                }
                distance = before[k] + y[k] * y[k] / self.diagonal[k];
            }
            upper = k;
            while distance >= limit {
                if k == n - 1 { return found; }
                k += 1;
                next(k, &mut z, &mut y, &mut step, &middle);
                distance = before[k] + y[k] * y[k] / self.diagonal[k];
            }
        }
    }

    /// `None` if a matrix is singular.
    fn round_in_turn(&self, least: f64) -> Option<Vec<Candidate>> {
        let (n, d) = (self.n, &self.diagonal);
        let phi = |x: f64| 0.5 * (1.0 + erf(x / f64::sqrt(2.0)));
        let spread = pow(d.iter().fold(1.0, |product, d| product * d), 1.0 / (2.0 * n as f64));
        // also if it is not a number
        if !(powi(2.0 * phi(1.0 / (2.0 * spread)) - 1.0, n as i64) > least) { return Some(Vec::new()); }

        let mut columns: Vec<Vec<f64>> = (0..n).map(|j| (0..n).map(|i| match i.cmp(&j) { Ordering::Less => 0.0, Ordering::Equal => 1.0, Ordering::Greater => self.low[at(i, j)] }).collect()).collect();
        let mut inverse = identity(n);
        if !solve_linear(&mut columns, &mut inverse, SINGULAR) { return None; }
        let mut integers: Vec<i64> = Vec::with_capacity(n);
        for i in 0..n {
            let sum = integers.iter().zip(&inverse[i]).fold(0.0, |sum, (&z, a)| sum + a * z as f64);
            integers.push(rint(self.estimates[i] + sum) as i64);
        }
        let first = 2.0 * phi(1.0 / (2.0 * d[0]) - 1.0);
        let probability = d[1..].iter().fold(first, |p, d| p * (2.0 * phi(1.0 / (2.0 * d)) - 1.0));
        Some(if probability > least { vec![Candidate { integers, distance: probability }] } else { Vec::new() })
    }

    fn original(&self, integers: &[i64]) -> Vec<i64> {
        (0..self.n).map(|i| integers.iter().enumerate().fold(0i64, |sum, (j, z)| sum.wrapping_add((self.back[j * self.n + i] as i64).wrapping_mul(*z)))).collect()
    }
}

/// Integers within a radius of a number, the closest first.
#[derive(Clone, Copy)]
struct Sampler { middle: f64, start: i64, sign: i64, least: i64, most: i64, steps: [i64; 2], current: i64 }

impl Sampler {
    fn new(middle: f64, radius: f64) -> Self {
        let start = rint(middle) as i64;
        let mut s = Self { middle, start, sign: if start as f64 <= middle { 1 } else { -1 }, least: 0, most: 0, steps: [0; 2], current: start };
        s.limit(radius);
        s
    }

    /// 0 alone is in range if the radius is not a number.
    fn limit(&mut self, radius: f64) { (self.least, self.most) = ((self.middle - radius).ceil() as i64, (self.middle + radius).floor() as i64); }

    fn in_range(&self) -> bool { self.least <= self.current && self.current <= self.most }

    fn advance(&mut self) {
        let [last, before] = self.steps;
        self.steps = [1 - 2 * last - before, last];
        self.current = self.start.wrapping_add(self.sign * self.steps[0]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// From P. Joosten and C. Tiberius, LAMBDA: FAQs, 2002.
    const COVARIANCE: [[f64; 3]; 3] = [[6.290, 5.978, 0.544], [5.978, 6.292, 2.340], [0.544, 2.340, 6.288]];
    const ESTIMATES: [f64; 3] = [5.450, 3.100, 2.970];

    #[test]
    fn known_example() {
        for method in [Method::Lambda, Method::ModifiedLambda] {
            let c = candidates(method, 2, &ESTIMATES, |i, j| COVARIANCE[i][j]).unwrap();
            assert_eq!([&c[0].integers[..], &c[1].integers[..]], [[5, 3, 4], [6, 4, 4]]);
            assert!((c[0].distance - 0.2183310953).abs() < 1e-9 && (c[1].distance - 0.3072725757).abs() < 1e-9);
        }
        assert_eq!(fix(Method::Lambda, 0.5, &ESTIMATES, |i, j| COVARIANCE[i][j]), Ok(None));
        assert_eq!(fix(Method::Lambda, 0.8, &ESTIMATES, |i, j| COVARIANCE[i][j]), Ok(Some(vec![5, 3, 4])));
    }

    #[test]
    fn refuses_what_has_no_answer() {
        for method in [Method::Lambda, Method::ModifiedLambda, Method::Bootstrapping(0.0)] {
            assert_eq!(candidates(method, 2, &[0.1, 0.2], |i, j| if i == j { 1.0 } else { 2.0 }), None);
            assert_eq!(candidates(method, 2, &[0.1, f64::NAN], |i, j| if i == j { 1.0 } else { 0.0 }), None);
            assert_eq!(candidates(method, 2, &[], |_, _| 1.0), None);
        }
        assert_eq!(fix(Method::Lambda, 0.5, &[0.1], |_, _| 1e-11), Err(Failure::Singular));
    }
}
