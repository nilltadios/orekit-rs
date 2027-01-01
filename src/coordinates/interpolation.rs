//! Hermite interpolation of places and turns with derivatives, as Orekit's `TimeStampedFieldPVCoordinatesHermiteInterpolator` and
//! `TimeStampedFieldAngularCoordinatesHermiteInterpolator`.
use super::{FieldRotation, FieldTurn, StampedPlace, StampedTurn, Triple};
use crate::errors::Error;
use crate::math::fast;
use crate::math::hermite::FieldHermite;
use crate::math::scalar::Scalar;
use crate::math::Convention::VectorOperator;
use crate::time::{FieldEpoch, Interpolation};
use std::f64::consts::PI;

/// A turn by an angle this small away from the opposite of no turn has no Rodrigues vector.
const NEARLY_OPPOSITE: f64 = -(1.0 - 1.0e-4);

impl<T: Scalar> StampedPlace<T> {
    /// The place on the curve through the samples around a date. Up to so many `derivatives` of the positions are used: 0, 1 for the velocities, 2 for the
    /// accelerations as well. An error also if two samples have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Result<Self, Error> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let mut h = FieldHermite::<T, 3>::with_capacity(near.len() * (derivatives + 1));
        for s in near { h.sample(s.at.since(at), &s.place.parts().map(|v| v.0)[..=derivatives])?; }
        let [position, velocity, acceleration] = h.derivatives(T::ZERO).map(Triple);
        Ok(super::FieldPlace { position, velocity, acceleration }.at(*at))
    }
}

impl<T: Scalar> StampedTurn<T> {
    /// The turn at a date from the samples around it, of which the rates (1) and also the accelerations (2) are used. An error also if two samples have the same date.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Result<Self, Error> {
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let n = near.len();
        // what is interpolated is the difference from a uniform turn; where that comes near the opposite of no turn, another start is tried
        let step = 2.0 * PI / n as f64;
        let limit = fast::min(NEARLY_OPPOSITE, -fast::cos(step / 4.0));
        let rate = if derivatives > 0 {
            near.iter().fold(Triple::ZERO, |sum, s| sum + s.turn.rate).times(1.0 / n as f64)
        } else {
            near.windows(2).fold(Triple::ZERO, |sum, s| sum + FieldTurn::estimate_rate(s[0].turn.rotation, s[1].turn.rotation, s[1].at.since(&s[0].at))).times(1.0 / (n as f64 - 1.0))
        };
        let mut uniform = FieldTurn::uniform(FieldRotation::IDENTITY, rate);
        'start: for _ in 0..n + 2 {
            let mut h = FieldHermite::<T, 3>::with_capacity(n * (derivatives + 1));
            let (mut sign, mut previous) = (1.0f64, FieldRotation::<T>::IDENTITY.0);
            for s in near {
                let dt = s.at.since(at);
                let rest = s.turn.without(uniform.shifted_by(dt));
                let q = rest.rotation.0;
                // the quaternion on the same side as the one before
                sign = 1f64.copysign(T::sum::<false>(&[(q[0], previous[0]), (q[1], previous[1]), (q[2], previous[2]), (q[3], previous[3])]).value() * sign);
                previous = q;
                if q[0].value() * sign < limit {
                    let aside = FieldRotation::from_axis_angle(Triple([T::ONE, T::ZERO, T::ZERO]), T::from(step), VectorOperator)?;
                    uniform = uniform.after(FieldTurn::uniform(aside, Triple::ZERO));
                    continue 'start;
                }
                h.sample(dt, &rest.modified_rodrigues(sign)[..=derivatives])?;
            }
            return Ok(FieldTurn::from_modified_rodrigues(h.derivatives(T::ZERO)).after(uniform).at(*at));
        }
        Err(Error::unchecked("attitudes between which every start comes near the opposite of no turn"))
    }
}
