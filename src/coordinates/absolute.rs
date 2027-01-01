//! Places with derivatives in a frame of their own, as Orekit's `FieldAbsolutePVCoordinates`.
use super::{FieldPlace, StampedPlace, Triple};
use crate::errors::Error;
use crate::frames::Frame;
use crate::math::scalar::Scalar;
use crate::time::{Dated, FieldEpoch, Interpolation, TimeOffset};

/// Position, velocity and acceleration at a date in a frame of a tree, or in one of any other kind `F`. In other frames of the tree they are given by
/// [`FieldTree`](crate::frames::FieldTree): see its functions `place`, `place_at` and `position_at`.
#[derive(Clone, Debug)]
pub struct FieldAbsolute<T, F = Frame> { pub frame: F, pub stamped: StampedPlace<T> }

impl<T: Scalar, F> Dated<T> for FieldAbsolute<T, F> { fn at(&self) -> FieldEpoch<T> { self.stamped.at } }

impl<T: Scalar, F: Clone + PartialEq> FieldAbsolute<T, F> {
    /// The place times a factor, at another date.
    pub fn by(&self, at: FieldEpoch<T>, a: T) -> Self { self.with(self.stamped.place.by(a).at(at)) }

    /// The sum of two or more places times these factors. None if they are not in the same frame.
    pub fn sum<const N: usize>(at: FieldEpoch<T>, a: [T; N], b: [&Self; N]) -> Option<Self> { b[0].made(&b, FieldPlace::sum(a, b.map(|b| b.stamped.place)).at(at)) }

    /// The place `end` as seen from `start`. None if they are not in the same frame.
    pub fn between(at: FieldEpoch<T>, start: &Self, end: &Self) -> Option<Self> { start.made(&[end], (end.stamped.place - start.stamped.place).at(at)) }

    fn made(&self, others: &[&Self], stamped: StampedPlace<T>) -> Option<Self> { others.iter().all(|b| b.frame == self.frame).then(|| self.with(stamped)) }
    fn with(&self, stamped: StampedPlace<T>) -> Self { Self { frame: self.frame.clone(), stamped } }

    pub fn shifted(&self, dt: f64) -> Self { self.with(self.stamped.shifted(dt)) }
    pub fn shifted_by(&self, dt: T) -> Self { self.with(self.stamped.shifted_by(dt)) }
    pub fn shifted_exact(&self, dt: TimeOffset) -> Self { self.with(self.stamped.shifted_exact(dt)) }

    /// The place at another date.
    pub fn place_at(&self, at: &FieldEpoch<T>) -> StampedPlace<T> {
        self.stamped.shifted_by(at.since(&self.stamped.at).addendum()).shifted_exact(at.date.since_exact(self.stamped.at.date))
    }

    /// The position at another date.
    pub fn position_at(&self, at: &FieldEpoch<T>) -> Triple<T> {
        let (dt, FieldPlace { position, velocity, acceleration }) = (at.since(&self.stamped.at), self.stamped.place);
        if dt.is_zero() { position } else { position + (velocity + acceleration.scale(dt / 2.0)).scale(dt) }
    }

    /// The same as [`StampedPlace::interpolate`]. An error also if the samples are not all in the same frame, which Orekit does not check.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Result<Self, Error> {
        let first = samples.first().ok_or_else(|| crate::time::too_few(0, rules.points))?;
        let places: Vec<_> = samples.iter().map(|s| (s.frame == first.frame).then_some(s.stamped)).collect::<Option<_>>().ok_or_else(|| Error::refused("places in different frames"))?;
        Ok(first.with(StampedPlace::interpolate(&places, at, rules, derivatives)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ephemeris::Frame;
    use crate::math::gradient::Gradient;
    use crate::time::Epoch;

    #[test]
    fn frames_are_not_mixed() {
        type N = Gradient<1>;
        let place = |x: f64| FieldPlace::new(Triple([N::variable(0, x), N::from(1.0), N::from(0.0)]), Triple([N::from(1.0); 3])).at(Epoch::J2000.shifted(x).into());
        let (a, b) = (FieldAbsolute { frame: Frame::Gcrf, stamped: place(1.0) }, FieldAbsolute { frame: Frame::Itrf, stamped: place(3.0) });
        let at = FieldEpoch::from(Epoch::J2000.shifted(2.0));
        assert!(FieldAbsolute::between(at, &a, &b).is_none() && FieldAbsolute::sum(at, [N::from(1.0); 2], [&a, &b]).is_none());
        assert!(FieldAbsolute::interpolate(&[a.clone(), b.clone()], &at, &Interpolation::default(), 1).is_err());
        let b = FieldAbsolute { frame: Frame::Gcrf, ..b };
        assert_eq!(FieldAbsolute::between(at, &a, &b).unwrap().stamped.place.position.0[0].v, 2.0);
        let found = FieldAbsolute::interpolate(&[a.clone(), b], &at, &Interpolation::default(), 0).unwrap();
        assert_eq!((found.stamped.place.position.0[0], found.stamped.place.velocity.0[1].v), (N::variable(0, 2.0), 0.0));
        assert_eq!(a.place_at(&at).place.position, a.position_at(&at));
    }
}
