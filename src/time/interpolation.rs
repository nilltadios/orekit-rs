//! Interpolation in time, with derivatives by whatever the samples and the dates depend on: the rules by which Orekit's interpolators choose their samples, and
//! Hermite interpolation of numbers.
use super::{Epoch, FieldEpoch};
use crate::ephemeris::window;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::hermite::FieldHermite;
use crate::math::scalar::Scalar;

/// Something at a date, as `FieldTimeStamped`.
pub trait Dated<T> { fn at(&self) -> FieldEpoch<T>; }

impl<T: Scalar> Dated<T> for FieldEpoch<T> { fn at(&self) -> FieldEpoch<T> { *self } }

/// How an interpolator chooses its samples. One that is made of others takes as many points as the one of them that needs most.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interpolation {
    pub points: usize,
    /// How far outside of the samples a date may be (s).
    pub threshold: f64,
}

impl Default for Interpolation { fn default() -> Self { Self { points: 2, threshold: 1e-3 } } }

impl Interpolation {
    /// The samples around a date, among samples in the order of their dates. If there are only as many as needed these are all of them, whatever the date. An error if
    /// there are too few, or the date is too far outside.
    pub fn neighbors<'a, S>(&self, samples: &'a [S], at: Epoch, date: impl Fn(&S) -> Epoch) -> Result<&'a [S], Error> {
        if self.points != 0 && samples.len() == self.points { Ok(samples) } else { self.around(samples, at, date) }
    }

    /// The same, but the date must not be too far outside even if there are only as many samples as needed.
    pub fn around<'a, S>(&self, samples: &'a [S], at: Epoch, date: impl Fn(&S) -> Epoch) -> Result<&'a [S], Error> {
        let n = samples.len();
        if n < self.points { return Err(too_few(n, self.points)); }
        if self.points == 0 { return Err(Error::new(Hipparchus::NumberTooSmall, [0.into(), 1.into()])); }
        if at.0.is_nan() {
            // Orekit's search ends in the last interval
            let end = n.min(n.saturating_sub(2).saturating_sub((self.points - 1) / 2) + self.points);
            return Ok(&samples[end - self.points..end]);
        }
        let (first, last) = (date(&samples[0]), date(&samples[n - 1]));
        let center = self.center(at, first, last);
        window(samples, self.points, center, date).ok_or_else(|| beyond(center, first, last))
    }

    /// The date around which samples are chosen: the first or the last date if this one is outside, but near enough.
    pub fn center(&self, at: Epoch, first: Epoch, last: Epoch) -> Epoch {
        let near = |end: Epoch| at.since(end).abs() <= self.threshold;
        if at < first && near(first) { first } else if at > last && near(last) { last } else { at }
    }
}

/// The error for fewer samples than are needed.
#[cold]
pub(crate) fn too_few(samples: usize, needed: usize) -> Error { Error::new(Orekit::NotEnoughCachedNeighbors, [samples.into(), needed.into()]) }

/// The error for a date that is not between the first and the last sample.
#[cold]
pub(crate) fn beyond(date: Epoch, first: Epoch, last: Epoch) -> Error {
    if date.since(first) < 0.0 { Error::new(Orekit::UnableToGenerateNewDataBefore, [first.into(), date.into(), first.since(date).into()]) } else { Error::new(Orekit::UnableToGenerateNewDataAfter, [last.into(), date.into(), date.since(last).into()]) }
}

/// How far a date is from one date to the next, from zero to one.
pub fn time_parameter<T: Scalar>(at: &FieldEpoch<T>, previous: &FieldEpoch<T>, next: &FieldEpoch<T>) -> T { at.since(previous) / next.since(previous) }

/// A number at a date, as `TimeStampedField`.
#[derive(Clone, Copy, Debug)]
pub struct Stamped<T> { pub value: T, pub at: FieldEpoch<T> }

impl<T: Scalar> Dated<T> for Stamped<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> Stamped<T> {
    /// The polynomial through the samples around a date. An error also if two of them have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation) -> Result<Self, Error> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let mut h = FieldHermite::<T, 1>::with_capacity(near.len());
        for s in near { h.sample(s.at.since(at), &[[s.value]])?; }
        let [value] = h.value(T::ZERO);
        Ok(Self { value, at: *at })
    }
}

/// A number with its derivative by time at a date, as `TimeStampedDoubleAndDerivative`.
#[derive(Clone, Copy, Debug)]
pub struct Moving<T> { pub value: T, pub rate: T, pub at: FieldEpoch<T> }

impl<T: Scalar> Dated<T> for Moving<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> Moving<T> {
    /// The polynomial through the samples around a date, with their derivatives. An error also if two of them have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation) -> Result<Self, Error> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let mut h = FieldHermite::<T, 1>::with_capacity(2 * near.len());
        for s in near { h.sample(s.at.since(at), &[[s.value], [s.rate]])?; }
        let [[value], [rate]] = h.derivatives(T::ZERO);
        Ok(Self { value, rate, at: *at })
    }
}

/// Two things at the same date, which is that of the first.
#[derive(Clone, Copy, Debug)]
pub struct Paired<A, B> { first: A, second: B }

impl<A, B> Paired<A, B> {
    /// An error if the dates differ by this tolerance (s) or more, or by a nanosecond if it is missing.
    pub fn new<T: Scalar>(first: A, second: B, tolerance: Option<f64>) -> Result<Self, Error> where A: Dated<T>, B: Dated<T> {
        if !first.at().is_close_to(&second.at(), tolerance.unwrap_or(1e-9)) { return Err(Error::new(Orekit::DatesMismatch, [first.at().date.into(), second.at().date.into()])); }
        Ok(Self { first, second })
    }
    pub fn first(&self) -> &A { &self.first }
    pub fn second(&self) -> &B { &self.second }
}

impl<T, A: Dated<T>, B> Dated<T> for Paired<A, B> { fn at(&self) -> FieldEpoch<T> { self.first.at() } }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn a_polynomial_with_the_derivatives_of_date_and_samples() {
        // 1 + p t + t^2, sampled every second
        let p = Gradient::<2>::variable(0, 3.0);
        let samples: Vec<_> = (0..6).map(|i| { let t = f64::from(i); Stamped { value: p * t + 1.0 + t * t, at: Epoch::J2000.shifted(t).into() } }).collect();
        let at = FieldEpoch::after(Epoch::J2000, Gradient::variable(1, 2.5));
        let rules = Interpolation { points: 3, ..Default::default() };
        let v = Stamped::interpolate(&samples, &at, &rules).unwrap().value;
        assert!((v.v - 14.75).abs() < 1e-13 && (v.d[0] - 2.5).abs() < 1e-13 && (v.d[1] - 8.0).abs() < 1e-13, "{v:?}");
        let outside = |t: f64| Stamped::interpolate(&samples, &Epoch::J2000.shifted(t).into(), &rules).is_ok();
        assert!(outside(-0.0005) && !outside(-0.002) && outside(5.0005) && !outside(5.002));
        assert!(Paired::new(samples[0], samples[1], None).is_err() && Paired::new(samples[0], samples[1], Some(1.5)).is_ok());
    }
}
