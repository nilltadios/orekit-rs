//! Integer numbers of cycles in carrier phases, from their estimates as real numbers and the covariance of those: Orekit's `LambdaMethod`,
//! `ModifiedLambdaMethod`, `IntegerBootstrapping`, and `AmbiguitySolver` with the ratio test. An ambiguity can be a number, or a parameter with a name that
//! says from which emitter to which receiver at which wavelength it is.
//!
//! As in Orekit, of several candidates at the same distance only one is given (F101), the LAMBDA method can miss the second best candidate
//! (F102), and the probabilities of bootstrapping are those of the inverse covariance (F103). A covariance that is not positive definite is
//! refused, where Orekit gives numbers without meaning or never returns (F104).
use crate::math::fast::{pow, powi, rint};
use crate::math::matrix::{decompose, identity, least_squares, solve as solve_linear};
use crate::math::special::erf;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::parameters::{Driver, Drivers};
use std::cmp::Ordering;
use std::collections::HashMap;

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

/// Finds up to `count` candidates, the closest first. An error if the covariance is not positive definite or something is not finite, and
/// where Orekit fails: without ambiguities, or for the modified method if one candidate for one ambiguity is wanted.
pub fn candidates(method: Method, count: usize, estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Result<Vec<Candidate>, Error> {
    if count == 0 || estimates.is_empty() || method == Method::ModifiedLambda && count == 1 && estimates.len() == 1 { return Err(Error::unchecked("there are no candidates")); }
    let mut p = Problem::new(estimates, covariance);
    if method == Method::ModifiedLambda { p.decompose_sorted(); } else { p.decompose(); }
    let sound = |x: &[f64]| x.iter().all(|x| x.is_finite());
    if !p.diagonal.iter().all(|&d| d > 0.0) || !sound(&p.diagonal) || !sound(&p.low) || !sound(estimates) { return Err(indefinite()); }
    let mut found = match method {
        Method::ModifiedLambda => { p.reduce_lazily(); p.search_modified(count) }
        Method::Lambda => { p.reduce(); p.invert(); p.search(count) }
        Method::Bootstrapping(least) => { p.reduce(); p.invert(); p.round_in_turn(least).ok_or_else(indefinite)? }
    };
    for c in &mut found { c.integers = p.original(&c.integers); }
    Ok(found)
}

#[cold]
fn indefinite() -> Error { Error::refused("the covariance of the ambiguities is not positive definite") }

/// The integers to fix ambiguities at, if the squared distance of the best candidate is at most `ratio` times that of the second. The covariance
/// is that of the ambiguities alone; see [`corrections`] for other parameters.
pub fn fix(method: Method, ratio: f64, estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Result<Option<Vec<i64>>, Error> {
    // not the same as larger, if both are zero
    fix_by(method, 2, |found| (found[0].distance / found[1].distance <= ratio).then_some(0), estimates, covariance)
}

/// The same with another test, which gets `count` candidates and may choose one of them.
pub fn fix_by(method: Method, count: usize, choose: impl FnOnce(&[Candidate]) -> Option<usize>, estimates: &[f64], covariance: impl Fn(usize, usize) -> f64) -> Result<Option<Vec<i64>>, Error> {
    let mut found = candidates(method, count, estimates, &covariance)?;
    if found.len() < count { return Ok(None); }
    let Some(chosen) = choose(&found) else { return Ok(None) };
    if !decompose(&mut columns(estimates.len(), covariance), &mut vec![0.0; estimates.len()], SINGULAR) { return Err(Hipparchus::SingularMatrix.into()); }
    Ok(Some(found.swap_remove(chosen).integers))
}

fn columns(n: usize, covariance: impl Fn(usize, usize) -> f64) -> Vec<Vec<f64>> { (0..n).map(|j| (0..n).map(|i| covariance(i.max(j), i.min(j))).collect()).collect() }

/// What to subtract from `others` more parameters of the same estimation after ambiguities were fixed at integers. `cross(i, k)` is the covariance of the
/// further parameter `i` and the ambiguity `k`. An error if the covariance of the ambiguities is singular. Orekit has the same in mind, but fails (F105).
pub fn corrections(estimates: &[f64], integers: &[i64], covariance: impl Fn(usize, usize) -> f64, others: usize, cross: impl Fn(usize, usize) -> f64) -> Result<Vec<f64>, Error> {
    let n = estimates.len();
    let mut gaps: Vec<f64> = estimates.iter().zip(integers).map(|(e, &z)| e - z as f64).collect();
    let mut x = vec![0.0; n];
    if !least_squares(&mut columns(n, covariance), &mut gaps, &mut x, SINGULAR) { return Err(Hipparchus::SingularMatrix.into()); }
    Ok((0..others).map(|i| (0..n).fold(0.0, |sum, k| sum + cross(i, k) * x[k])).collect())
}

/// An ambiguity of a signal on its way from an emitter to a receiver, as Orekit's `AmbiguityDriver`.
#[derive(Clone, Debug, PartialEq)]
pub struct Ambiguity { pub emitter: String, pub receiver: String, pub wavelength: f64, pub value: f64 }

impl Ambiguity {
    /// The name that Orekit gives to the parameter: it ends with the frequency in units of 10.23 MHz.
    pub fn name(&self) -> String {
        let f = crate::measurements::C / (self.wavelength * F0);
        format!("ambiguity-{}-{}-{}", self.emitter, self.receiver, format_two_decimals(f))
    }
}

/// Formats `f` as Java's `String.format(Locale.US, "%.2f", f)`: shortest decimal rounded half-up away from zero.
fn format_two_decimals(f: f64) -> String {
    if f.is_nan() { return "NaN".into(); }
    if f.is_infinite() { return if f.is_sign_negative() { "-Infinity" } else { "Infinity" }.into(); }
    let s = f.to_string();
    let (sign, rest) = s.strip_prefix('-').map_or(("", s.as_str()), |r| ("-", r));
    let (int, frac) = rest.split_once('.').unwrap_or((rest, ""));
    if frac.len() <= 2 { return format!("{sign}{int}.{frac:0<2}"); }
    let mut digits: Vec<u8> = int.bytes().chain(frac.bytes().take(2)).collect();
    if frac.as_bytes()[2] >= b'5' {
        let mut carry = true;
        for d in digits.iter_mut().rev() {
            if !carry { break; }
            if *d == b'9' { *d = b'0'; } else { *d += 1; carry = false; }
        }
        if carry { digits.insert(0, b'1'); }
    }
    let split = digits.len() - 2;
    let out = String::from_utf8(digits).unwrap();
    format!("{sign}{}.{}", &out[..split], &out[split..])
}

/// All ambiguities of some measurements, each of them once, as Orekit's `AmbiguityCache`: those of wavelengths that differ in the last digit are not the same.
#[derive(Clone, Debug, Default)]
pub struct Ambiguities { pub all: Vec<Ambiguity>, places: HashMap<(String, String, u64), usize> }

impl Ambiguities {
    /// The place of an ambiguity in `all`, where it is added with a value of 0 if it is new.
    pub fn place(&mut self, emitter: &str, receiver: &str, wavelength: f64) -> usize {
        let key = (emitter.to_string(), receiver.to_string(), wavelength.to_bits());
        *self.places.entry(key).or_insert_with(|| {
            self.all.push(Ambiguity { emitter: emitter.to_string(), receiver: receiver.to_string(), wavelength, value: 0.0 });
            self.all.len() - 1
        })
    }
}

/// The same for ambiguities that are parameters: each is one of some [`Drivers`].
#[derive(Clone, Debug, Default)]
pub struct Cache { all: Ambiguities, ids: Vec<usize> }

impl Cache {
    /// The parameter for a signal, by its number among `all`, where it is added with a value of 0 if it is new.
    pub fn parameter(&mut self, all: &mut Drivers, emitter: &str, receiver: &str, wavelength: f64) -> usize {
        let place = self.all.place(emitter, receiver, wavelength);
        if place == self.ids.len() { self.ids.push(all.insert(Driver::of(&self.all.all[place].name(), 0.0, SCALE, Driver::FREE))); }
        self.ids[place]
    }
}

/// Those of the `ambiguities` that are to be found and not fixed at an integer already.
pub fn free(all: &Drivers, ambiguities: &[usize]) -> Vec<usize> {
    let is_free = |d: &Driver| {
        let (near, [least, most]) = (rint(d.value()), d.limits());
        (near - least).abs().max((most - near).abs()) > 1e-15
    };
    ambiguities.iter().copied().filter(|&id| all[id].selected && is_free(&all[id])).collect()
}

/// How to fix ambiguities that are parameters after an orbit determination, as Orekit's `AmbiguitySolver` does it: the best of two candidates counts if its squared distance is at most `ratio` times that of the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Solver { pub method: Method, pub ratio: f64 }

impl Solver {
    /// Fixes all of the `ambiguities` at integers, to which both limits and the value of each are set, and gives them, or nothing if the integers are not sure. `estimated` are the parameters of the measurements in their order in the
    /// `covariance`, where they come after `first` others. An error if one of the ambiguities was not estimated, if some of them are not free, or if something else than orbits and ambiguities was estimated, with which Orekit fails
    /// (F105 in docs/UPSTREAM-FINDINGS.md); see [`fix_by`] and [`corrections`] for these. Then the parameters stay as they are, except for those before one whose integer is beyond its limits.
    pub fn fix(&self, all: &mut Drivers, ambiguities: &[usize], estimated: &[usize], first: usize, covariance: &[Vec<f64>]) -> Result<Vec<usize>, Error> {
        let others = || Error::refused("some ambiguities are not free, or something else than orbits and ambiguities was estimated");
        let place = |id: usize| estimated.iter().position(|&e| all[e].name == all[id].name).ok_or_else(|| {
            let names: Vec<&str> = estimated.iter().map(|&e| all[e].name.as_str()).collect();
            Error::new(Orekit::UnsupportedParameterName, [all[id].name.as_str().into(), names.join(", ").into()])
        });
        let places = free(all, ambiguities).into_iter().map(place).collect::<Result<Vec<_>, _>>()?;
        if places.len() < ambiguities.len() { return Err(others()); }
        let values: Vec<f64> = ambiguities.iter().map(|&id| all[id].value()).collect();
        let entry = |i: usize, j: usize| covariance.get(first + places[i]).and_then(|row| row.get(first + places[j])).copied().unwrap_or(f64::NAN);
        let Some(integers) = fix(self.method, self.ratio, &values, entry)? else { return Ok(Vec::new()) };
        if places.len() != estimated.len() || covariance.len() != first + estimated.len() {
            // Orekit gets there only after it has fixed some of them
            let mut tried = all.clone();
            for (&place, &integer) in places.iter().zip(&integers) { tried.set_least(estimated[place], integer as f64)?; }
            return Err(others());
        }
        for (&place, &integer) in places.iter().zip(&integers) {
            all.set_least(estimated[place], integer as f64)?;
            all.set_most(estimated[place], integer as f64)?;
        }
        Ok(places.into_iter().map(|p| estimated[p]).collect())
    }
}

/// Lets an ambiguity have any value again.
pub fn unfix(all: &mut Drivers, ambiguity: usize) {
    // there is always room for these
    let _ = all.set_least(ambiguity, f64::NEG_INFINITY).and_then(|()| all.set_most(ambiguity, f64::INFINITY));
}

/// Size of a small change of an ambiguity (cycles).
const SCALE: f64 = 67_108_864.0;

/// Base frequency of navigation satellites (Hz).
const F0: f64 = 1.023e7;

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
                    // this forgets that others may lie between it and the best ones (F102)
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
    use crate::errors::Own;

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
    fn parameters_are_fixed() {
        let (mut all, mut cache) = (Drivers::new(), Cache::default());
        let ids: Vec<usize> = ["G01", "G02", "G03", "G02"].iter().map(|s| cache.parameter(&mut all, s, "station", 0.19)).collect();
        assert_eq!(ids[1], ids[3]);
        assert_eq!(all[ids[0]].name, "ambiguity-G01-station-154.24");
        let ids = &ids[..3];
        for (&id, value) in ids.iter().zip(ESTIMATES) { all.set(id, value); all.select(id, true); }
        // after two others, and in another order
        let order = [2, 0, 1];
        let estimated = order.map(|k| ids[k]);
        let covariance: Vec<Vec<f64>> = (0..5).map(|i| (0..5).map(|j| if i < 2 || j < 2 { f64::NAN } else { COVARIANCE[order[i - 2]][order[j - 2]] }).collect()).collect();
        let values = |all: &Drivers| ids.iter().map(|&id| all[id].value()).collect::<Vec<f64>>();
        let solver = |ratio| Solver { method: Method::Lambda, ratio };
        assert_eq!(solver(0.5).fix(&mut all, ids, &estimated, 2, &covariance), Ok(vec![]));
        assert_eq!(values(&all), ESTIMATES);
        assert_eq!(solver(0.8).fix(&mut all, ids, &estimated[..2], 2, &covariance), Err(Error::new(Orekit::UnsupportedParameterName, ["ambiguity-G02-station-154.24".into(), "ambiguity-G03-station-154.24, ambiguity-G01-station-154.24".into()])));
        assert_eq!(solver(0.8).fix(&mut all, ids, &estimated, 2, &covariance).map(|f| f.len()), Ok(3));
        assert_eq!(values(&all), [5.0, 3.0, 4.0]);
        assert!(free(&all, ids).is_empty());
        assert!(solver(0.8).fix(&mut all, ids, &estimated, 2, &covariance).unwrap_err().is(Own::Refused));
        unfix(&mut all, ids[1]);
        assert_eq!(free(&all, ids), [ids[1]]);
    }

    #[test]
    fn another_test_may_choose_any_candidate() {
        let covariance = |i: usize, j: usize| COVARIANCE[i][j];
        for method in [Method::Lambda, Method::ModifiedLambda] {
            let c = candidates(method, 3, &ESTIMATES, covariance).unwrap();
            for (i, c) in c.iter().enumerate() { assert_eq!(fix_by(method, 3, |found| { assert_eq!(found.len(), 3); Some(i) }, &ESTIMATES, covariance), Ok(Some(c.integers.clone()))); }
            assert_eq!(fix_by(method, 3, |_| None, &ESTIMATES, covariance), Ok(None));
        }
        // bootstrapping finds one candidate only
        assert_eq!(fix_by(Method::Bootstrapping(0.0), 2, |_| panic!("too few candidates"), &ESTIMATES, covariance), Ok(None));
        assert!(fix_by(Method::Bootstrapping(0.0), 1, |_| Some(0), &ESTIMATES, covariance).unwrap().is_some());
    }

    #[test]
    fn refuses_what_has_no_answer() {
        for method in [Method::Lambda, Method::ModifiedLambda, Method::Bootstrapping(0.0)] {
            assert!(candidates(method, 2, &[0.1, 0.2], |i, j| if i == j { 1.0 } else { 2.0 }).unwrap_err().is(Own::Refused));
            assert!(candidates(method, 2, &[0.1, f64::NAN], |i, j| if i == j { 1.0 } else { 0.0 }).unwrap_err().is(Own::Refused));
            assert!(candidates(method, 2, &[], |_, _| 1.0).unwrap_err().is(Own::Unchecked));
        }
        assert_eq!(fix(Method::Lambda, 0.5, &[0.1], |_, _| 1e-11), Err(Hipparchus::SingularMatrix.into()));
    }

    #[test]
    fn ambiguity_name_matches_java() {
        let named = |wavelength| Ambiguity { emitter: "G01".into(), receiver: "ST1".into(), wavelength, value: 0.0 }.name();
        assert_eq!(named(0.0), "ambiguity-G01-ST1-Infinity");
        assert_eq!(named(-0.0), "ambiguity-G01-ST1--Infinity");
        assert_eq!(named(f64::from_bits(0x3d7d4e234400ec57)), "ambiguity-G01-ST1-17592186044416.13");
        assert_eq!(named(-f64::from_bits(0x3d7d4e234400ec57)), "ambiguity-G01-ST1--17592186044416.13");
        assert_eq!(named(1.0e-23), "ambiguity-G01-ST1-2930522561094819000000000.00");
        assert_eq!(named(f64::NAN), "ambiguity-G01-ST1-NaN");
    }
}
