//! Interpolation in time, with derivatives by whatever the samples and the dates depend on: the rules by which Orekit's interpolators choose their samples, and
//! Hermite interpolation of numbers.
use super::{Epoch, FieldEpoch};
use crate::ephemeris::window;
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
    /// The samples around a date, among samples in the order of their dates. If there are only as many as needed these are all of them, whatever the date. None if
    /// there are too few, or the date is too far outside.
    pub fn neighbors<'a, S>(&self, samples: &'a [S], at: Epoch, date: impl Fn(&S) -> Epoch) -> Option<&'a [S]> {
        if self.points != 0 && samples.len() == self.points { Some(samples) } else { self.around(samples, at, date) }
    }

    /// The same, but the date must not be too far outside even if there are only as many samples as needed.
    pub fn around<'a, S>(&self, samples: &'a [S], at: Epoch, date: impl Fn(&S) -> Epoch) -> Option<&'a [S]> {
        let n = samples.len();
        if self.points == 0 || n < self.points { return None; }
        if at.0.is_nan() {
            // Orekit's search ends in the last interval
            let end = n.min(n.saturating_sub(2).saturating_sub((self.points - 1) / 2) + self.points);
            return Some(&samples[end - self.points..end]);
        }
        window(samples, self.points, self.center(at, date(&samples[0]), date(&samples[n - 1])), date)
    }

    /// The date around which samples are chosen: the first or the last date if this one is outside, but near enough.
    pub fn center(&self, at: Epoch, first: Epoch, last: Epoch) -> Epoch {
        let near = |end: Epoch| at.since(end).abs() <= self.threshold;
        if at < first && near(first) { first } else if at > last && near(last) { last } else { at }
    }
}

/// How far a date is from one date to the next, from zero to one.
pub fn time_parameter<T: Scalar>(at: &FieldEpoch<T>, previous: &FieldEpoch<T>, next: &FieldEpoch<T>) -> T { at.since(previous) / next.since(previous) }

/// A number at a date, as `TimeStampedField`.
#[derive(Clone, Copy, Debug)]
pub struct Stamped<T> { pub value: T, pub at: FieldEpoch<T> }

impl<T: Scalar> Dated<T> for Stamped<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> Stamped<T> {
    /// The polynomial through the samples around a date. None also if two of them have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation) -> Option<Self> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let mut h = FieldHermite::<T, 1>::with_capacity(near.len());
        if !near.iter().all(|s| h.add(s.at.since(at), &[[s.value]])) { return None; }
        let [value] = h.value(T::ZERO);
        Some(Self { value, at: *at })
    }
}

/// A number with its derivative by time at a date, as `TimeStampedDoubleAndDerivative`.
#[derive(Clone, Copy, Debug)]
pub struct Moving<T> { pub value: T, pub rate: T, pub at: FieldEpoch<T> }

impl<T: Scalar> Dated<T> for Moving<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> Moving<T> {
    /// The polynomial through the samples around a date, with their derivatives. None also if two of them have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation) -> Option<Self> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let mut h = FieldHermite::<T, 1>::with_capacity(2 * near.len());
        if !near.iter().all(|s| h.add(s.at.since(at), &[[s.value], [s.rate]])) { return None; }
        let [[value], [rate]] = h.derivatives(T::ZERO);
        Some(Self { value, rate, at: *at })
    }
}

/// Two things at the same date, which is that of the first.
#[derive(Clone, Copy, Debug)]
pub struct Paired<A, B> { first: A, second: B }

impl<A, B> Paired<A, B> {
    /// None if the dates differ by this tolerance (s) or more, or by a nanosecond if it is missing.
    pub fn new<T: Scalar>(first: A, second: B, tolerance: Option<f64>) -> Option<Self> where A: Dated<T>, B: Dated<T> {
        first.at().is_close_to(&second.at(), tolerance.unwrap_or(1e-9)).then_some(Self { first, second })
    }
    pub fn first(&self) -> &A { &self.first }
    pub fn second(&self) -> &B { &self.second }
}

impl<T, A: Dated<T>, B> Dated<T> for Paired<A, B> { fn at(&self) -> FieldEpoch<T> { self.first.at() } }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    /// Two things belong together only if their dates differ by less than a nanosecond.
    #[test]
    fn pairs_at_different_dates() {
        let at = |t: f64| Stamped { value: 1.0, at: FieldEpoch::after(Epoch::J2000, t) };
        assert_eq!([0.0, 1e-10, 1e-8, 1e-5].map(|t| Paired::new::<f64>(at(0.0), at(t), None).is_some()), [true, true, false, false]);
    }

    /// Orekit's search among dates ends in the last interval if the date is not a number.
    #[test]
    fn samples_around_no_date() {
        let samples: [Epoch; 8] = std::array::from_fn(|i| Epoch::J2000.shifted(i as f64));
        let nowhere = Epoch::J2000.shifted(f64::NAN);
        let first = |points| Interpolation { points, ..Default::default() }.around(&samples, nowhere, |d| *d).map(|s| s[0].since(Epoch::J2000));
        assert_eq!([1, 2, 3, 4, 5].map(first), [6.0, 6.0, 5.0, 4.0, 3.0].map(Some));
    }

    #[test]
    fn a_polynomial_with_the_derivatives_of_date_and_samples() {
        // 1 + p t + t^2, sampled every second
        let p = Gradient::<2>::variable(0, 3.0);
        let samples: Vec<_> = (0..6).map(|i| { let t = f64::from(i); Stamped { value: p * t + 1.0 + t * t, at: Epoch::J2000.shifted(t).into() } }).collect();
        let at = FieldEpoch::after(Epoch::J2000, Gradient::variable(1, 2.5));
        let rules = Interpolation { points: 3, ..Default::default() };
        let v = Stamped::interpolate(&samples, &at, &rules).unwrap().value;
        assert!((v.v - 14.75).abs() < 1e-13 && (v.d[0] - 2.5).abs() < 1e-13 && (v.d[1] - 8.0).abs() < 1e-13, "{v:?}");
        let outside = |t: f64| Stamped::interpolate(&samples, &Epoch::J2000.shifted(t).into(), &rules).is_some();
        assert!(outside(-0.0005) && !outside(-0.002) && outside(5.0005) && !outside(5.002));
        assert!(Paired::new(samples[0], samples[1], None).is_none() && Paired::new(samples[0], samples[1], Some(1.5)).is_some());
    }
}
