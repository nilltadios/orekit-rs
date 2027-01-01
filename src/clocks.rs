//! Clock models: how far a clock is ahead (s), its rate and its acceleration, as numbers or with derivatives, by the date and by whatever the
//! terms of the models depend on.
//!
//! All of them have the bits of Orekit's `ClockModel` and `FieldClockModel`. Those whose terms are
//! parameters with names are in [`Model`].
mod named;
pub use named::{term_suffix, Model, Reading, Term};

use crate::ephemeris::window;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::gradient::Gradient;
use crate::time::{beyond, given_up, too_few, Dated, Epoch, Interpolation, TimeOffset};
use std::array::from_fn;
use std::ops::{Add, Neg, Sub};

pub use crate::math::scalar::Scalar as Value;
pub use crate::time::FieldEpoch as When;

/// Offset of a clock (s), its rate and acceleration (1/s) at a date. As a sample, the last two may be NaN if they are not known.
#[derive(Clone, Copy, Debug)]
pub struct Offset<T> { pub at: When<T>, pub bias: T, pub rate: T, pub acceleration: T }

impl<T: Value> PartialEq for Offset<T> {
    fn eq(&self, b: &Self) -> bool { self.at == b.at && self.bias == b.bias && self.rate == b.rate && self.acceleration == b.acceleration }
}

impl<T: Value> Offset<T> {
    /// The offset at another date with this rate and acceleration.
    pub fn value(&self, at: &When<T>) -> T {
        let dt = at.since(&self.at);
        dt * (dt * self.acceleration + self.rate) + self.bias
    }

    /// From the bias, the rate and the acceleration, of which the last ones may be missing and are zero then.
    pub fn from_terms(at: When<T>, terms: &[T]) -> Result<Self, Error> {
        let term = |i: usize| terms.get(i).copied().unwrap_or(T::ZERO);
        if terms.len() > 3 { return Err(Orekit::CannotParseData.into()); }
        Ok(Self { at, bias: term(0), rate: term(1), acceleration: term(2) })
    }

    /// The same without derivatives.
    pub fn plain(&self) -> Offset<f64> { Offset { at: self.at.date.into(), bias: self.bias.value(), rate: self.rate.value(), acceleration: self.acceleration.value() } }
}

/// The sum of two offsets, at the date of the first.
impl<T: Value> Add for Offset<T> {
    type Output = Self;
    fn add(self, b: Self) -> Self { Self { at: self.at, bias: self.bias + b.bias, rate: self.rate + b.rate, acceleration: self.acceleration + b.acceleration } }
}

/// The difference of two offsets, at the date of the first.
impl<T: Value> Sub for Offset<T> {
    type Output = Self;
    fn sub(self, b: Self) -> Self { Self { at: self.at, bias: self.bias - b.bias, rate: self.rate - b.rate, acceleration: self.acceleration - b.acceleration } }
}

impl<T: Value> Neg for Offset<T> {
    type Output = Self;
    fn neg(self) -> Self { Self { at: self.at, bias: -self.bias, rate: -self.rate, acceleration: -self.acceleration } }
}

impl<T: Value> Dated<T> for Offset<T> { fn at(&self) -> When<T> { self.at } }

/// Offsets at some dates, in their order, of which the nearest `points` are used for each date.
#[derive(Clone, Debug)]
pub struct Samples<T> { offsets: Vec<Offset<T>>, points: usize }

impl<T: Value> Samples<T> {
    /// An error if there are fewer than `points` samples, or none.
    pub fn new(mut offsets: Vec<Offset<T>>, points: usize) -> Result<Self, Error> {
        if offsets.len() < points { return Err(too_few(offsets.len(), points)); }
        if points == 0 { return Err(Error::new(Hipparchus::NumberTooSmall, [0.into(), 1.into()])); }
        offsets.sort_by_key(|o| o.at.date);
        Ok(Self { offsets, points })
    }
}

impl<T> Samples<T> {
    /// Dates of the first and of the last one.
    fn validity(&self) -> [Epoch; 2] { [0, self.offsets.len() - 1].map(|i| self.offsets[i].at.date) }
}

impl<T: Copy> Samples<T> {
    fn map<U>(&self, f: &impl Fn(T) -> U) -> Samples<U> {
        let when = |w: &When<T>| When { date: w.date, shift: f(w.shift) };
        Samples { points: self.points, offsets: self.offsets.iter().map(|o| Offset { at: when(&o.at), bias: f(o.bias), rate: f(o.rate), acceleration: f(o.acceleration) }).collect() }
    }
}

/// A model of a clock.
#[derive(Clone, Debug)]
pub enum Clock<T> {
    /// Always the same offset.
    Constant(T),
    /// The terms for each power of the time since the reference date, which only a polynomial with more than one term needs.
    Polynomial { reference: Option<When<T>>, terms: Vec<T> },
    /// Hermite interpolation of samples, not outside of them.
    Sampled(Samples<T>),
    /// One model after the other, each from its date on, where dates increase; no model where there is none.
    Aggregated(Vec<(Epoch, Option<Clock<T>>)>),
    Sum(Box<[Clock<T>; 2]>),
    /// The first minus the second.
    Difference(Box<[Clock<T>; 2]>),
}

const PAST: Epoch = Epoch(TimeOffset::NEG_INFINITY);
const FUTURE: Epoch = Epoch(TimeOffset::POS_INFINITY);

impl<T> Clock<T> {
    /// The offset with the numbers that `read` makes of those in the model. A polynomial without a reference date has no name here for its error, only the end of one.
    pub fn offset_by<U: Value>(&self, at: &When<U>, read: &impl Fn(&T) -> U) -> Result<Offset<U>, Error> { self.offset_at(at, read, false) }

    /// The same, or as Orekit's models with derivatives (`strict`), whose polynomials need a term and a reference date.
    fn offset_at<U: Value>(&self, at: &When<U>, read: &impl Fn(&T) -> U, strict: bool) -> Result<Offset<U>, Error> {
        let when = |w: &When<T>| When { date: w.date, shift: read(&w.shift) };
        let both = |[a, b]: &[Self; 2], join: fn(U, U) -> U| {
            let (a, b) = (a.offset_at(at, read, strict)?, b.offset_at(at, read, strict)?);
            Ok(Offset { at: a.at, bias: join(a.bias, b.bias), rate: join(a.rate, b.rate), acceleration: join(a.acceleration, b.acceleration) })
        };
        match self {
            Self::Constant(bias) => Ok(Offset { at: *at, bias: read(bias), rate: U::ZERO, acceleration: U::ZERO }),
            Self::Polynomial { reference, terms } => {
                if strict && terms.is_empty() { return Err(Hipparchus::EmptyPolynomialsCoefficientsArray.into()); }
                if strict && reference.is_none() { return Err(Error::unchecked("derivatives of a polynomial without a reference date")); }
                let dt = match reference { Some(r) => at.since(&when(r)), None if terms.len() < 2 => U::ZERO, None => return Err(undated()) };
                let [bias, rate, acceleration] = polynomial(terms.len(), |i| read(&terms[i]), dt);
                Ok(Offset { at: *at, bias, rate, acceleration })
            }
            Self::Sampled(s) => hermite(window(&s.offsets, s.points, at.date, |o| o.at.date).ok_or_else(|| { let [first, last] = s.validity(); beyond(at.date, first, last) })?.iter().map(|o| Offset { at: when(&o.at), bias: read(&o.bias), rate: read(&o.rate), acceleration: read(&o.acceleration) }), at),
            Self::Aggregated(_) if at.date.0.is_nan() => Err(given_up(at.date)),
            Self::Aggregated(spans) => {
                let model = spans[..spans.partition_point(|s| s.0 <= at.date)].last().and_then(|s| s.1.as_ref());
                model.ok_or_else(|| Error::new(Orekit::NoDataGenerated, [at.date.into()]))?.offset_at(at, read, strict)
            }
            Self::Sum(pair) => both(pair, |a, b| a + b),
            Self::Difference(pair) => both(pair, |a, b| a - b),
        }
    }

    /// Whether each polynomial has the reference date that it needs, also where another model counts. Orekit has no derivatives of any of them otherwise.
    fn has_dates(&self) -> bool { self.undated_at(None, &mut 0).is_none() }

    /// The number, among all polynomials, of the first one without the reference date that it needs; of those that count at a date if there is one.
    fn undated_at(&self, date: Option<Epoch>, before: &mut usize) -> Option<usize> {
        match self {
            Self::Constant(_) | Self::Sampled(_) => None,
            Self::Polynomial { reference, terms } => { *before += 1; (reference.is_none() && terms.len() > 1).then_some(*before - 1) }
            Self::Aggregated(spans) => {
                let now = date.map(|date| spans.partition_point(|s| s.0 <= date));
                let mut found = None;
                for (i, span) in spans.iter().enumerate() {
                    let lacking = span.1.as_ref().and_then(|clock| clock.undated_at(date, before));
                    if now.is_none_or(|now| i + 1 == now) { found = found.or(lacking); }
                }
                found
            }
            Self::Sum(pair) | Self::Difference(pair) => pair.iter().map(|clock| clock.undated_at(date, before)).fold(None, Option::or),
        }
    }
}

impl<T: Value> Clock<T> {
    /// A clock that is always right.
    pub const PERFECT: Self = Self::Constant(T::ZERO);

    pub fn offset(&self, at: &When<T>) -> Result<Offset<T>, Error> { self.offset_by(at, &|&t| t) }
}

impl<T: Copy> Clock<T> {
    /// First and last date of the model, infinite if it has none. An error for an aggregate without a model.
    pub fn validity(&self) -> Result<[Epoch; 2], Error> {
        match self {
            Self::Constant(_) | Self::Polynomial { .. } => Ok([PAST, FUTURE]),
            Self::Sampled(s) => Ok(s.validity()),
            Self::Aggregated(spans) => {
                let ends = spans.iter().position(|s| s.1.is_some()).zip(spans.iter().rposition(|s| s.1.is_some()));
                let (first, last) = ends.ok_or_else(|| Error::new(Orekit::NotEnoughData, [0.into()]))?;
                Ok([spans[first].0, spans.get(last + 1).map_or(FUTURE, |s| s.0)])
            }
            Self::Sum(pair) | Self::Difference(pair) => {
                let ([a, b], [c, d]) = (pair[0].validity()?, pair[1].validity()?);
                Ok([a.max(c), b.min(d)])
            }
        }
    }

    /// The same model with other numbers: with derivatives, or without them.
    pub fn map<U>(&self, f: &impl Fn(T) -> U) -> Clock<U> {
        let when = |w: &When<T>| When { date: w.date, shift: f(w.shift) };
        let pair = |[a, b]: &[Self; 2]| Box::new([a.map(f), b.map(f)]);
        match self {
            Self::Constant(v) => Clock::Constant(f(*v)),
            Self::Polynomial { reference, terms } => Clock::Polynomial { reference: reference.as_ref().map(when), terms: terms.iter().map(|&t| f(t)).collect() },
            Self::Sampled(s) => Clock::Sampled(s.map(f)),
            Self::Aggregated(spans) => Clock::Aggregated(spans.iter().map(|(start, clock)| (*start, clock.as_ref().map(|c| c.map(f)))).collect()),
            Self::Sum(p) => Clock::Sum(pair(p)),
            Self::Difference(p) => Clock::Difference(pair(p)),
        }
    }
}

impl Clock<f64> {
    /// The model with derivatives by some of its terms: `indices` gives for each term of all polynomials, in their order, the number of the parameter
    /// that it is, if it is one. What comes after the last index has none.
    pub fn with_parameters<const N: usize>(&self, indices: &[Option<usize>]) -> Clock<Gradient<N>> { self.vary(&mut indices.iter().copied()) }

    fn vary<const N: usize>(&self, indices: &mut impl Iterator<Item = Option<usize>>) -> Clock<Gradient<N>> {
        let mut term = |v: f64| indices.next().flatten().map_or(Gradient::constant(v), |i| Gradient::variable(i, v));
        match self {
            Self::Polynomial { reference, terms } => Clock::Polynomial { reference: reference.map(|r| r.date.into()), terms: terms.iter().map(|&t| term(t)).collect() },
            Self::Constant(_) | Self::Sampled(_) => self.map(&Gradient::constant),
            Self::Aggregated(spans) => Clock::Aggregated(spans.iter().map(|(start, clock)| (*start, clock.as_ref().map(|c| c.vary(indices)))).collect()),
            Self::Sum(p) => Clock::Sum(Box::new([p[0].vary(indices), p[1].vary(indices)])),
            Self::Difference(p) => Clock::Difference(Box::new([p[0].vary(indices), p[1].vary(indices)])),
        }
    }
}

/// Interpolates `points` of the samples, which are sorted by date, at a date that is at most `threshold` seconds outside of them; if there
/// are no more samples than that, at any date.
pub fn interpolate<T: Value>(samples: &[Offset<T>], points: usize, threshold: f64, at: &When<T>) -> Result<Offset<T>, Error> {
    hermite(Interpolation { points, threshold }.neighbors(samples, at.date, |o| o.at.date)?.iter().copied(), at)
}

/// The error of a polynomial that has no reference date and needs one.
#[cold]
fn undated() -> Error { Error::new(Orekit::NoReferenceDateForParameter, [term_suffix(0).into()]) }

/// A polynomial with `n` terms and its first two derivatives.
fn polynomial<T: Value>(mut n: usize, terms: impl Fn(usize) -> T, t: T) -> [T; 3] {
    if n == 0 { return [T::ZERO; 3]; }
    from_fn(|order| {
        let term = |i: usize| (0..order).fold(terms(i + order), |v, k| v * (i + order - k) as f64);
        // each derivative has one term less, and those that are zero at the end do not count
        if order > 0 { n = n.saturating_sub(1); }
        if n == 0 { return T::ZERO; }
        while n > 1 && term(n - 1).is_zero() { n -= 1; }
        (0..n - 1).rev().fold(term(n - 1), |v, i| t * v + term(i))
    })
}

/// Hermite interpolation by divided differences through all the samples.
fn hermite<T: Value>(samples: impl ExactSizeIterator<Item = Offset<T>>, at: &When<T>) -> Result<Offset<T>, Error> {
    let half = (T::ONE * 2.0).inverse();
    let mut nodes: Vec<(T, T)> = Vec::with_capacity(3 * samples.len());
    let mut sums = [T::ZERO; 3];
    let mut powers = [T::ONE, T::ZERO, T::ZERO];
    for s in samples {
        let x = s.at.since(at);
        let known = if s.rate.value().is_nan() { 1 } else if s.acceleration.value().is_nan() { 2 } else { 3 };
        for (i, y) in [s.bias, s.rate, s.acceleration * half].into_iter().enumerate().take(known) {
            // the lower diagonal of the table, in which the conditions of this sample come first
            let n = nodes.len();
            nodes.insert(n - i, (x, y));
            let mut top = y;
            for (x0, y0) in nodes[..n - i].iter_mut().rev() {
                if x.same(*x0) { return Err(Error::new(Hipparchus::DuplicatedAbscissaDivisionByZero, [x.value().into()])); }
                top = (x - *x0).inverse() * (top - *y0);
                *y0 = top;
            }
            for j in (0..3).rev() {
                sums[j] = sums[j] + top * powers[j];
                powers[j] = powers[j] * (T::ZERO - x);
                if j > 0 { powers[j] = powers[j] + T::from(j as f64) * powers[j - 1]; }
            }
        }
    }
    let [bias, rate, acceleration] = sums;
    Ok(Offset { at: *at, bias, rate, acceleration })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(t: f64) -> When<f64> { Epoch::J2000.shifted(t).into() }

    #[test]
    fn polynomials_and_what_is_made_of_them() {
        let line = Clock::Polynomial { reference: Some(at(0.0)), terms: vec![1.0, 2.0, 3.0, 4.0, 0.0] };
        let o = line.offset(&at(2.0)).unwrap();
        assert_eq!([o.bias, o.rate, o.acceleration], [49.0, 62.0, 54.0]);
        assert_eq!(o.value(&at(1.0)), 49.0 - 62.0 + 54.0);
        let sum = Clock::Sum(Box::new([line.clone(), Clock::Constant(1.0)]));
        assert_eq!(sum.offset(&at(2.0)).unwrap().bias, 50.0);
        assert_eq!(Clock::Difference(Box::new([sum, line.clone()])).offset(&at(2.0)).unwrap().bias, 1.0);
        // without a date only a constant makes sense
        assert!(Clock::Polynomial { reference: None, terms: vec![1.0, 2.0] }.offset(&at(0.0)).unwrap_err().is(Orekit::NoReferenceDateForParameter));
        assert_eq!(Clock::Polynomial { reference: None, terms: vec![1.0] }.offset(&at(0.0)).unwrap().rate, 0.0);
        assert_eq!(Clock::Polynomial { reference: None, terms: vec![] }.offset(&at(0.0)).unwrap().bias, 0.0);
        let later = Clock::Aggregated(vec![(PAST, None), (at(0.0).date, Some(line)), (at(9.0).date, None)]);
        assert_eq!(later.validity(), Ok([at(0.0).date, at(9.0).date]));
        assert!(later.offset(&at(-1.0)).is_err() && later.offset(&at(9.0)).is_err() && later.offset(&at(0.0)).is_ok());
    }

    #[test]
    fn samples_give_back_the_polynomial_and_its_derivatives() {
        let reference = Epoch::J2000;
        let line = Clock::Polynomial { reference: Some(When::from(reference)), terms: [1.0, 2.0, 3.0].iter().enumerate().map(|(i, &v)| Gradient::<3>::variable(i, v)).collect() };
        let offsets = (0..5).map(|i| line.offset(&reference.shifted(f64::from(i)).into()).unwrap()).collect::<Vec<_>>();
        let sampled = Clock::Sampled(Samples::new(offsets.clone(), 2).unwrap());
        let date = reference.shifted(1.5).into();
        let o = sampled.offset(&date).unwrap();
        assert!((o.bias.v - 10.75).abs() < 1e-12 && o.bias.d.iter().zip([1.0, 1.5, 2.25]).all(|(a, b)| (a - b).abs() < 1e-12), "{o:?}");
        assert!(sampled.offset(&reference.shifted(4.5).into()).is_err());
        assert!(interpolate(&offsets, 2, 1.0, &reference.shifted(4.5).into()).is_ok());
        assert!(Samples::new(offsets, 6).is_err());
    }
}
