//! Places with derivatives in a frame of their own, as Orekit's `FieldAbsolutePVCoordinates`.
use super::{FieldPlace, StampedPlace, Triple};
use crate::ephemeris::Frame;
use crate::math::scalar::Scalar;
use crate::time::{Dated, FieldEpoch, Interpolation, TimeOffset};
use std::fmt;

/// Why something with derivatives is not given in a frame.
#[derive(Clone, Debug, PartialEq)]
pub enum FrameError {
    /// What has derivatives cannot be converted from the first frame to the second one yet.
    NotConverted(Frame, Frame),
    /// Orekit itself refuses the orbit.
    Orbit,
}

impl fmt::Display for FrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotConverted(from, to) => write!(f, "orbits and coordinates with derivatives cannot be converted from the frame {from:?} to {to:?} yet"),
            Self::Orbit => write!(f, "there is no such orbit"),
        }
    }
}

impl std::error::Error for FrameError {}

/// Position, velocity and acceleration at a date in a frame. Another frame is refused wherever one is asked for.
#[derive(Clone, Debug)]
pub struct FieldAbsolute<T> { pub frame: Frame, pub stamped: StampedPlace<T> }

impl<T: Scalar> Dated<T> for FieldAbsolute<T> { fn at(&self) -> FieldEpoch<T> { self.stamped.at } }

impl<T: Scalar> FieldAbsolute<T> {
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

    fn check(&self, wanted: &Frame) -> Result<(), FrameError> { if self.frame == *wanted { Ok(()) } else { Err(FrameError::NotConverted(self.frame.clone(), wanted.clone())) } }

    /// The place at its own date in a frame.
    pub fn in_frame(&self, wanted: &Frame) -> Result<StampedPlace<T>, FrameError> { self.check(wanted).map(|()| self.stamped) }

    /// The place at another date in a frame.
    pub fn place_at(&self, at: &FieldEpoch<T>, wanted: &Frame) -> Result<StampedPlace<T>, FrameError> {
        self.check(wanted)?;
        Ok(self.stamped.shifted_by(at.since(&self.stamped.at).addendum()).shifted_exact(at.date.since_exact(self.stamped.at.date)))
    }

    /// The position at another date in a frame.
    pub fn position_at(&self, at: &FieldEpoch<T>, wanted: &Frame) -> Result<Triple<T>, FrameError> {
        self.check(wanted)?;
        let (dt, FieldPlace { position, velocity, acceleration }) = (at.since(&self.stamped.at), self.stamped.place);
        Ok(if dt.is_zero() { position } else { position + (velocity + acceleration.scale(dt / 2.0)).scale(dt) })
    }

    /// The same as [`StampedPlace::interpolate`]. None also if the samples are not all in the same frame, which Orekit does not check.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Option<Self> {
        let first = samples.first()?;
        let places: Vec<_> = samples.iter().map(|s| (s.frame == first.frame).then_some(s.stamped)).collect::<Option<_>>()?;
        Some(first.with(StampedPlace::interpolate(&places, at, rules, derivatives)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::time::Epoch;

    #[test]
    fn frames_are_not_mixed() {
        type N = Gradient<1>;
        let place = |x: f64| FieldPlace::new(Triple([N::variable(0, x), N::from(1.0), N::from(0.0)]), Triple([N::from(1.0); 3])).at(Epoch::J2000.shifted(x).into());
        let (a, b) = (FieldAbsolute { frame: Frame::Gcrf, stamped: place(1.0) }, FieldAbsolute { frame: Frame::Itrf, stamped: place(3.0) });
        let at = FieldEpoch::from(Epoch::J2000.shifted(2.0));
        assert!(FieldAbsolute::between(at, &a, &b).is_none() && FieldAbsolute::sum(at, [N::from(1.0); 2], [&a, &b]).is_none());
        assert!(FieldAbsolute::interpolate(&[a.clone(), b.clone()], &at, &Interpolation::default(), 1).is_none());
        let b = FieldAbsolute { frame: Frame::Gcrf, ..b };
        assert_eq!(FieldAbsolute::between(at, &a, &b).unwrap().stamped.place.position.0[0].v, 2.0);
        let found = FieldAbsolute::interpolate(&[a.clone(), b], &at, &Interpolation::default(), 0).unwrap();
        assert_eq!((found.stamped.place.position.0[0], found.stamped.place.velocity.0[1].v), (N::variable(0, 2.0), 0.0));
        let refused = a.place_at(&at, &Frame::Itrf).unwrap_err();
        assert!(refused.to_string().contains("Gcrf to Itrf"));
        assert_eq!(a.place_at(&at, &Frame::Gcrf).unwrap().place.position, a.position_at(&at, &Frame::Gcrf).unwrap());
    }
}
