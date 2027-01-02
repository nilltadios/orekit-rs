//! Sums of periodic terms (Poisson series) from tables of the user.
use super::arguments::{lines, FieldArguments};
use super::polynomial::{blanks, is_blank, Polynomial};
use crate::frames::poisson::{polynomial, polynomial_rate, Arguments};
use crate::frames::sidereal;
use crate::math::fast;
use crate::math::scalar::Scalar;
use crate::tessellation::java_map;
use crate::time::JULIAN_CENTURY;
use std::collections::HashMap;

/// What the columns of a table hold; they are counted from 1. Without the columns of the Delaunay arguments no table can be read.
#[derive(Clone, Debug, Default)]
pub struct Columns {
    /// Number of all columns.
    pub total: usize,
    /// A column that may be empty.
    pub optional: Option<usize>,
    /// The multiplier of the sidereal time; not together with `doodson`.
    pub gamma: Option<usize>,
    /// The first of the six Doodson multipliers, and the Doodson number.
    pub doodson: Option<(usize, usize)>,
    /// The first of the five multipliers of the arguments of the Moon and the Sun.
    pub delaunay: Option<usize>,
    /// The first of the nine multipliers of the planets and the precession.
    pub planetary: Option<usize>,
    /// The columns of the sine and the cosine amplitudes with their units, by power of the time.
    pub sin_cos: Vec<[Option<(usize, f64)>; 2]>,
    /// How the polynomial is written, if there is one.
    pub polynomial: Option<Polynomial>,
}

/// One periodic term: multipliers of the sidereal time, the five arguments of the Moon and the Sun and the nine of the planets, and polynomials for the amplitudes of the sine and
/// the cosine of each function.
#[derive(Clone, Debug, PartialEq)]
pub struct Term { pub multipliers: [i32; 15], pub amplitudes: Vec<Vec<[f64; 2]>> }

/// A polynomial and periodic terms, in the order in which Orekit adds them.
#[derive(Clone, Debug, PartialEq)]
pub struct PoissonSeries { pub polynomial: Vec<f64>, pub terms: Vec<Term> }

/// Several series with their common terms put together, as Orekit computes them: the sums are rounded otherwise than those of the single series.
#[derive(Clone, Debug, PartialEq)]
pub struct Compiled { polynomials: Vec<Vec<f64>>, terms: Vec<Term> }

/// What a column must hold.
#[derive(Clone, Copy, PartialEq)]
enum Kind { Any, Optional, Integer, Real, Doodson }

impl Kind {
    fn fits(self, field: &str) -> bool {
        match self {
            Self::Any | Self::Optional => true,
            Self::Integer => all_digits(unsigned(field)),
            Self::Real => is_real(unsigned(field)),
            Self::Doodson => field.split_once(['.', ',']).is_some_and(|(a, b)| all_digits(a) && matches!(a.len(), 2 | 3) && all_digits(b) && b.len() == 3),
        }
    }
}

impl Columns {
    fn kinds(&self) -> Result<Vec<Kind>, String> {
        if self.gamma.is_some() && self.doodson.is_some() { return Err("a table cannot have both the sidereal time and Doodson multipliers".into()); }
        let mut kinds = vec![Kind::Any; self.total];
        let blocks = [(self.optional, 1, Kind::Optional), (self.gamma, 1, Kind::Integer), (self.doodson.map(|d| d.0), 6, Kind::Integer), (self.doodson.map(|d| d.1), 1, Kind::Doodson),
            (self.delaunay, 5, Kind::Integer), (self.planetary, 9, Kind::Integer)];
        let amplitudes = self.sin_cos.iter().flatten().flatten().map(|a| (Some(a.0), 1, Kind::Real));
        for (first, count, kind) in blocks.into_iter().chain(amplitudes) {
            let Some(first) = first else { continue };
            let columns = first.checked_sub(1).and_then(|k| kinds.get_mut(k..k + count)).ok_or_else(|| format!("there is no column {first} for so many values"))?;
            columns.fill(kind);
        }
        Ok(kinds)
    }

    /// Reads a table. Lines that have not the right columns are skipped, as are titles; the title of a part (`j = 1 Number of terms = 253`) says how many amplitudes it must have,
    /// and after one with `j = 0` the lines must be numbered in their first column.
    pub fn read(&self, text: &str) -> Result<PoissonSeries, String> {
        let kinds = self.kinds()?;
        let mut polynomial = self.polynomial.is_none().then(Vec::new);
        let (mut number, mut announced, mut count, mut degree) = (None::<i32>, -1, 0, 0);
        let (mut keys, mut terms, mut known) = (Vec::new(), Vec::new(), HashMap::new());
        for (i, line) in lines(text).enumerate() {
            let line = line.replace('\u{2212}', "-");
            let wrong = |what: &str| format!("line {}: {what}: {line}", i + 1);
            if let Some(fields) = fields(&line, &kinds) {
                if let Some(n) = number.as_mut() {
                    if fields[0].parse() != Ok(*n) { return Err(wrong(&format!("this should be number {n}"))); }
                    *n += 1;
                }
                let multipliers = self.multipliers(&fields).map_err(wrong)?;
                let key = key(&multipliers).ok_or_else(|| wrong("the multipliers are too large or too many"))?;
                if multipliers[0] != 0 && multipliers[6..] != [0; 9] { return Err(wrong("the sidereal time and planets cannot be in one term")); }
                let mut amplitudes = Vec::new();
                for (d, columns) in self.sin_cos.iter().enumerate() {
                    let mut pair = [0.0; 2];
                    for (value, column) in pair.iter_mut().zip(columns) {
                        if let &Some((k, factor)) = column { *value = factor * fields[k - 1].parse::<f64>().map_err(|_| wrong("cannot read an amplitude"))?; }
                    }
                    if pair != [0.0; 2] { amplitudes.push((degree as usize + d, pair)); }
                }
                if amplitudes.is_empty() { continue; }
                count += amplitudes.len() as i32;
                let k = *known.entry(key).or_insert_with(|| { keys.push(key); terms.push(Term { multipliers, amplitudes: vec![Vec::new()] }); terms.len() - 1 });
                for (d, pair) in amplitudes { terms[k].add(0, d, pair); }
            } else if let Some((next, terms)) = title(&line) {
                let (next, terms) = next.parse::<i32>().ok().zip(terms.parse().ok()).ok_or_else(|| wrong("cannot read a number"))?;
                if next != degree + 1 && (degree, next) != (0, 0) { return Err(wrong(&format!("the part j = {} is missing", degree + 1))); }
                if next == 0 { number = Some(1); } else if count != announced { return Err(wrong(&format!("there are {count} amplitudes before this line and not {announced}"))); }
                (announced, count, degree) = (terms, 0, next);
            } else if let (None, Some(form)) = (&polynomial, &self.polynomial) { polynomial = form.read(&line).map_err(|e| wrong(&e))?; }
        }
        let Some(polynomial) = polynomial else { return Err("there is no polynomial".into()) };
        if terms.is_empty() { return Err("there are no terms".into()); }
        if announced > 0 && count != announced { return Err(format!("there are {count} amplitudes at the end and not {announced}")); }
        Ok(PoissonSeries { polynomial, terms: in_java_order(&keys, terms) })
    }

    fn multipliers(&self, fields: &[&str]) -> Result<[i32; 15], &'static str> {
        const LARGE: &str = "cannot read an integer";
        fn block<const N: usize>(fields: &[&str], first: usize) -> Result<[i32; N], &'static str> {
            let mut all = [0; N];
            for (m, field) in all.iter_mut().zip(&fields[first - 1..]) { *m = field.parse().map_err(|_| LARGE)?; }
            Ok(all)
        }
        let doodson = self.doodson.map(|(first, number)| Ok((block::<6>(fields, first)?, fields[number - 1].replace(['.', ','], "").parse::<i32>().map_err(|_| LARGE)?))).transpose()?;
        let mut all = [0; 15];
        if let Some(k) = self.gamma { [all[0]] = block(fields, k)?; }
        let delaunay: [i32; 5] = block(fields, self.delaunay.ok_or("the columns of the Delaunay arguments are not known")?)?;
        all[1..6].copy_from_slice(&delaunay);
        if let Some(k) = self.planetary { all[6..].copy_from_slice(&block::<9>(fields, k)?); }
        if let Some((multipliers, number)) = doodson && number > 0 {
            all[0] = multipliers[0];
            for m in &mut all[1..6] { *m = m.wrapping_neg(); }
            let [tau, l, l_prime, f, d, omega] = [all[0], all[1], all[2], all[3], all[4], all[5]];
            let sum = |a: i32, b: i32| a.wrapping_add(b);
            let other = [tau, sum(tau, sum(sum(l, f), d)), l_prime.wrapping_sub(d), l.wrapping_neg(), f.wrapping_sub(omega), l_prime.wrapping_neg()];
            if number != doodson_number(multipliers) || number != doodson_number(other) { return Err("the Doodson number does not fit the multipliers"); }
        }
        Ok(all)
    }
}

fn doodson_number(m: [i32; 6]) -> i32 { m[1..].iter().fold(m[0], |all, &c| all.wrapping_mul(10).wrapping_add(c.wrapping_add(5))) }

impl Term {
    fn add(&mut self, function: usize, degree: usize, amplitudes: [f64; 2]) {
        let all = &mut self.amplitudes[function];
        if all.len() <= degree { all.resize(degree + 1, [0.0; 2]); }
        for (a, b) in all[degree].iter_mut().zip(amplitudes) { *a += b; }
    }

    /// The arguments that count: Orekit leaves out others in terms of the most common kinds.
    fn arguments(&self) -> &'static [usize] {
        let m = &self.multipliers;
        let none = |k: &[usize]| k.iter().all(|&k| m[k] == 0);
        if none(&[0, 1, 2, 3, 4, 5]) { &[6, 7, 8, 9, 10, 11, 12, 13, 14] }
        else if none(&[0, 6, 7, 8, 9, 10, 11, 12, 13, 14]) { &[1, 2, 3, 4, 5] }
        else if m[0] != 0 { &[0, 1, 2, 3, 4, 5] }
        else if none(&[2, 12, 13, 14]) { &[1, 3, 4, 5, 6, 7, 8, 9, 10, 11] }
        else { &[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14] }
    }

    fn sum(&self, angles: &[f64; 15]) -> f64 { self.arguments().iter().map(|&k| f64::from(self.multipliers[k]) * angles[k]).reduce(|a, b| a + b).unwrap_or(0.0) }

    fn values(&self, at: &Arguments) -> impl Iterator<Item = f64> {
        let (sin, cos) = fast::sin_cos(self.sum(&at.angle));
        self.amplitudes.iter().map(move |all| {
            let [s, c] = all.iter().rev().fold([0.0; 2], |v, a| [v[0] * at.tc + a[0], v[1] * at.tc + a[1]]);
            s * sin + c * cos
        })
    }

    fn rates(&self, at: &Arguments) -> impl Iterator<Item = f64> {
        let (sin, cos) = fast::sin_cos(self.sum(&at.angle));
        let rate = self.sum(&at.rate);
        self.amplitudes.iter().map(move |all| {
            let ([mut s, mut c], [mut s_rate, mut c_rate]) = ([0.0; 2], [0.0; 2]);
            for (j, a) in all.iter().enumerate().skip(1).rev() {
                (s, c) = (s * at.tc + a[0], c * at.tc + a[1]);
                (s_rate, c_rate) = (s_rate * at.tc + j as f64 * a[0], c_rate * at.tc + j as f64 * a[1]);
            }
            if let Some(a) = all.first() {
                (s, c) = (s * at.tc + a[0], c * at.tc + a[1]);
                (s_rate, c_rate) = (s_rate / JULIAN_CENTURY, c_rate / JULIAN_CENTURY);
            }
            (s_rate - c * rate) * sin + (c_rate + s * rate) * cos
        })
    }
}

/// The same at dates with derivatives.
impl Term {
    fn sum_at<T: Scalar>(&self, angles: &[T; 15]) -> T { self.arguments().iter().map(|&k| angles[k] * f64::from(self.multipliers[k])).reduce(|a, b| a + b).unwrap_or(T::ZERO) }

    fn values_at<T: Scalar>(&self, at: &FieldArguments<T>) -> impl Iterator<Item = T> {
        let (sin, cos) = self.sum_at(&at.angle).sin_cos();
        self.amplitudes.iter().map(move |all| {
            let [s, c] = [0, 1].map(|k| all.iter().rev().fold(T::ZERO, |v, a| v * at.tc + a[k]));
            s * sin + c * cos
        })
    }

    fn rates_at<T: Scalar>(&self, at: &FieldArguments<T>) -> impl Iterator<Item = T> {
        let (sin, cos) = self.sum_at(&at.angle).sin_cos();
        let rate = self.sum_at(&at.rate);
        self.amplitudes.iter().map(move |all| {
            let [s, c] = [0, 1].map(|k| all.iter().rev().fold(T::ZERO, |v, a| v * at.tc + a[k]));
            let [s_rate, c_rate] = [0, 1].map(|k| {
                let sum = all.iter().enumerate().skip(1).rev().fold(T::ZERO, |v, (j, a)| v * at.tc + j as f64 * a[k]);
                if all.is_empty() { sum } else { sum / JULIAN_CENTURY }
            });
            (s_rate - c * rate) * sin + (c_rate + s * rate) * cos
        })
    }
}

/// Adds with the rounding error kept apart.
fn add([high, low]: &mut [f64; 2], x: f64) {
    let sum = *high + x;
    let x1 = sum - *high;
    let h1 = sum - x1;
    *low += (*high - h1) + (x - x1);
    *high = sum;
}

impl PoissonSeries {
    pub fn value(&self, at: &Arguments) -> f64 {
        let mut sum = [0.0; 2];
        for v in self.terms.iter().filter_map(|t| t.values(at).next()) { add(&mut sum, v); }
        polynomial(&self.polynomial, at.tc) + (sum[0] + sum[1])
    }

    /// The value at a date with derivatives. Orekit does not keep the rounding errors apart here, so the value can differ in its last bits from that of [`PoissonSeries::value`].
    pub fn value_at<T: Scalar>(&self, at: &FieldArguments<T>) -> T {
        sidereal::polynomial(&self.polynomial, at.tc) + self.terms.iter().filter_map(|t| t.values_at(at).next()).fold(T::ZERO, |sum, v| sum + v)
    }
}

impl Compiled {
    pub fn new(series: &[&PoissonSeries]) -> Self {
        let (mut keys, mut terms, mut known) = (Vec::new(), Vec::<Term>::new(), HashMap::new());
        for t in series.iter().flat_map(|s| &s.terms) {
            known.entry(t.multipliers).or_insert_with(|| {
                // the terms of a series all have a key
                keys.push(key(&t.multipliers).unwrap_or_default());
                terms.push(Term { multipliers: t.multipliers, amplitudes: vec![Vec::new(); series.len()] });
                terms.len() - 1
            });
        }
        for (i, s) in series.iter().enumerate() {
            for t in &s.terms { for (d, &pair) in t.amplitudes[0].iter().enumerate() { terms[known[&t.multipliers]].add(i, d, pair); } }
        }
        Self { polynomials: series.iter().map(|s| s.polynomial.clone()).collect(), terms: in_java_order(&keys, terms) }
    }

    /// The values of all series.
    pub fn values(&self, at: &Arguments) -> Vec<f64> {
        let mut sums = vec![[0.0; 2]; self.polynomials.len()];
        for t in &self.terms { for (sum, v) in sums.iter_mut().zip(t.values(at)) { add(sum, v); } }
        sums.iter().zip(&self.polynomials).map(|(sum, p)| sum[0] + (sum[1] + polynomial(p, at.tc))).collect()
    }

    /// Their derivatives with respect to the time in seconds. The rates of the arguments must be known.
    pub fn rates(&self, at: &Arguments) -> Vec<f64> {
        let mut sums = vec![0.0; self.polynomials.len()];
        for t in &self.terms { for (sum, v) in sums.iter_mut().zip(t.rates(at)) { *sum += v; } }
        sums.iter().zip(&self.polynomials).map(|(sum, p)| sum + polynomial_rate(p, at.tc)).collect()
    }

    /// The values of all series at a date with derivatives.
    pub fn values_at<T: Scalar>(&self, at: &FieldArguments<T>) -> Vec<T> {
        let mut sums = vec![T::ZERO; self.polynomials.len()];
        for t in &self.terms { for (sum, v) in sums.iter_mut().zip(t.values_at(at)) { *sum = *sum + v; } }
        sums.iter().zip(&self.polynomials).map(|(&sum, p)| sum + sidereal::polynomial(p, at.tc)).collect()
    }

    /// Their derivatives with respect to the time in seconds, at a date with derivatives by anything.
    pub fn rates_at<T: Scalar>(&self, at: &FieldArguments<T>) -> Vec<T> {
        let mut sums = vec![T::ZERO; self.polynomials.len()];
        for t in &self.terms { for (sum, v) in sums.iter_mut().zip(t.rates_at(at)) { *sum = *sum + v; } }
        sums.iter().zip(&self.polynomials).map(|(&sum, p)| sum + sidereal::polynomial_rate(p, at.tc)).collect()
    }
}

/// Orekit keeps the terms in a hash map and adds them in the order of its entries.
fn in_java_order(keys: &[i64], terms: Vec<Term>) -> Vec<Term> {
    let mut terms: Vec<Option<Term>> = terms.into_iter().map(Some).collect();
    java_map::order(keys.iter().copied()).into_iter().filter_map(|k| terms[k].take()).collect()
}

/// The number under which Orekit keeps a term: a bit for each multiplier that is not zero, and seven bits for its value. There is room for seven of them.
fn key(multipliers: &[i32; 15]) -> Option<i64> {
    let (mut key, mut shift) = (0i64, 15);
    for (k, &m) in multipliers.iter().enumerate().filter(|m| *m.1 != 0) {
        if shift > 57 || !(-64..64).contains(&m) { return None; }
        key |= 1 << k | (i64::from(m) + 64) << shift;
        shift += 7;
    }
    Some(key)
}

/// The values in a line, if it has the right columns: an empty one counts where there are two blanks for it.
fn fields<'t>(line: &'t str, kinds: &[Kind]) -> Option<Vec<&'t str>> {
    let mut all: Vec<&str> = line.split(is_blank).filter(|f| !f.is_empty()).collect();
    if all.len() + 1 == kinds.len() {
        let k = kinds.iter().position(|&k| k == Kind::Optional)?;
        let blanks_before = |rest: &str| rest.len() - blanks(rest).len();
        let start = |f: &str| f.as_ptr() as usize - line.as_ptr() as usize;
        let room = if kinds.len() == 1 { true }
            else if k == 0 { blanks_before(line) >= 1 }
            else { blanks_before(&line[start(all[k - 1]) + all[k - 1].len()..]) >= if k == all.len() { 1 } else { 2 } };
        if !room { return None; }
        all.insert(k, "");
    }
    (all.len() == kinds.len() && all.iter().zip(kinds).all(|(f, k)| k.fits(f))).then_some(all)
}

/// The numbers in the title of a part: `j = 0  Number  of terms = 1037`.
fn title(line: &str) -> Option<(&str, &str)> {
    let (first, second) = blanks(line).strip_prefix('j')?.split_once('=').filter(|s| blanks(s.0).is_empty())?.1.split_once('=')?;
    let first = blanks(first);
    let number = first.trim_end_matches(|c: char| c.is_ascii_alphabetic() || is_blank(c));
    let second = second.trim_matches(is_blank);
    (all_digits(number) && number.len() < first.len() && all_digits(second)).then_some((number, second))
}

fn unsigned(field: &str) -> &str { field.strip_prefix(['-', '+']).unwrap_or(field) }

fn all_digits(field: &str) -> bool { !field.is_empty() && field.bytes().all(|b| b.is_ascii_digit()) }

fn is_real(field: &str) -> bool {
    let (number, exponent) = field.split_once(['e', 'E']).map_or((field, None), |(n, e)| (n, Some(e)));
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    let (whole, part) = number.split_once('.').unwrap_or((number, "0"));
    digits(whole) && digits(part) && !(whole.is_empty() && part.is_empty()) && !number.is_empty() && exponent.is_none_or(|e| all_digits(unsigned(e)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_a_number() {
        for (text, real) in [("1.5", true), ("1", true), (".5", true), ("5.", true), ("1e-3", true), ("", false), (".", false), ("e5", false), ("1e", false), ("1a.5", false), ("1.5a", false), ("a", false)] { assert_eq!(is_real(text), real, "{text}"); }
    }
}
