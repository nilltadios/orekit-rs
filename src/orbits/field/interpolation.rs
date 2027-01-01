//! Hermite interpolation of orbits with derivatives, as Orekit's `FieldOrbitHermiteInterpolator`.
use super::{normalize_angle, FieldElements, FieldOrbit};
use crate::coordinates::StampedPlace;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::hermite::FieldHermite;
use crate::math::scalar::Scalar;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, FieldEpoch, Interpolation};

impl<T: Scalar> Dated<T> for FieldOrbit<T> { fn at(&self) -> FieldEpoch<T> { self.at } }

impl<T: Scalar> FieldOrbit<T> {
    /// The orbit at a date from the samples around it, in the variables of the first of these. `derivatives` is about Cartesian orbits, as in
    /// [`StampedPlace::interpolate`]; the rates of elements are used if other forces than the attraction of the central body act on all of these orbits. It fails
    /// if two of them have the same date, or if any two samples in a row have different central bodies.
    pub fn interpolate(samples: &[Self], at: &FieldEpoch<T>, rules: &Interpolation, derivatives: usize) -> Result<Self, Error> {
        if let Some([a, b]) = samples.array_windows().find(|[a, b]| a.mu.value() != b.mu.value()) { return Err(Error::new(Orekit::OrbitsMusMismatch, [a.mu.value().into(), b.mu.value().into()])); }
        let near = rules.neighbors(samples, at.date, |s| s.at.date).ok_or_else(|| Error::told("no samples near this date"))?;
        let &Self { variables, mu, .. } = near.first().ok_or_else(|| Error::told("no samples near this date"))?;
        if variables == Variables::Cartesian {
            let places = near.iter().map(Self::stamped).collect::<Result<Vec<_>, _>>()?;
            let found = StampedPlace::interpolate(&places, at, &Interpolation { points: near.len(), ..*rules }, derivatives).ok_or_else(|| Error::told("no samples near this date"))?;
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
            let x = orbit.at.since(at);
            if !h.add(x, &[y, d][..=usize::from(with_rates)]) { return Err(Error::new(Hipparchus::DuplicatedAbscissaDivisionByZero, [x.value().into()])); }
        }
        let [values, rates] = h.derivatives(T::ZERO);
        Self::with_rates(FieldElements { variables: variables.with_angle(Anomaly::Mean), values }, rates, *at, mu)
    }
}
