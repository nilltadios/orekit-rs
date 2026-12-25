//! Hermite interpolation of orbits with derivatives, as Orekit's `FieldOrbitHermiteInterpolator`.
use super::{normalize_angle, FieldElements, FieldOrbit};
use crate::coordinates::StampedPlace;
use crate::math::hermite::FieldHermite;
use crate::math::scalar::Scalar;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, FieldEpoch, Interpolation};

impl<T: Scalar> Dated<T> for FieldOrbit<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> FieldOrbit<T> {
    /// The orbit at a date from the samples around it, in the variables of the first of these. `derivatives` is about Cartesian orbits, as in
    /// [`StampedPlace::interpolate`]; the rates of elements are used if other forces than the attraction of the central body act on all of these orbits. None also
    /// if two of them have the same date, or if any two samples in a row have different central bodies.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Option<Self> {
        if samples.windows(2).any(|s| s[0].mu.value() != s[1].mu.value()) { return None; }
        let near = rules.neighbors(samples, at.date, |s| s.at.date)?;
        let &Self { variables, mu, .. } = near.first()?;
        if variables == Variables::Cartesian {
            let places = near.iter().map(Self::stamped).collect::<Option<Vec<_>>>()?;
            let found = StampedPlace::interpolate(&places, at, &Interpolation { points: near.len(), ..*rules }, derivatives)?;
            return Self::from_place(variables, found.place, *at, mu);
        }
        let with_rates = near.iter().all(|orbit| orbit.forced);
        let mut h = FieldHermite::<T, 6>::with_capacity(near.len() * 2);
        let mut previous: Option<(FieldEpoch<T>, [T; 6])> = None;
        for orbit in near {
            let orbit = orbit.convert(variables)?;
            let (mut y, mut d) = (orbit.values, orbit.rates);
            y[5] = orbit.angle(Anomaly::Mean)?;
            if with_rates { d[5] = orbit.angle_rate(Anomaly::Mean)?; }
            if let Some((date, before)) = previous {
                // angles go on from the sample before
                let ahead = before[5] + orbit.mean_motion() * orbit.at.since(&date);
                y[5] = normalize_angle(y[5], ahead);
                let others = match variables { Variables::Keplerian(_) => 3..5, Variables::Circular(_) => 4..5, _ => 0..0 };
                for k in others { y[k] = normalize_angle(y[k], before[k]); }
            }
            previous = Some((orbit.at, y));
            if !h.add(orbit.at.since(at), &[y, d][..=usize::from(with_rates)]) { return None; }
        }
        let [values, rates] = h.derivatives(T::ZERO);
        Self::with_rates(FieldElements { variables: variables.with_angle(Anomaly::Mean), values }, rates, *at, mu)
    }
}
