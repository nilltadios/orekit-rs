//! Two-body motion with derivatives, as `FieldKeplerianPropagator`.
use super::formula::{Analytical, Formula};
use super::laws::AlongFrame;
use super::state::DEFAULT_MASS;
use super::{Error, FieldLaw, FieldPath, FieldState};
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::orbits::Anomaly;
use crate::time::{Dated, FieldEpoch, FieldSpans};
use std::sync::Arc;

/// Where a satellite is if only the central body acts: on the orbit through the closest state before, with the mass of that.
#[derive(Clone, Debug)]
pub struct Kepler<T> { mu: T, spans: FieldSpans<(FieldPath<T>, T), T> }

impl<T: Scalar> Kepler<T> {
    /// The orbit with its mean anomaly and this attraction of the central body, without rates by other forces.
    fn fixed(path: &FieldPath<T>, mu: T) -> Result<FieldPath<T>, Error> {
        let FieldPath::Orbit(orbit, frame) = path else { return Err(Error::Path) };
        Ok(FieldPath::Orbit(orbit.elements().with_angle(Anomaly::Mean).and_then(|elements| FieldOrbit::new(elements, orbit.at, mu)).ok().ok_or(Error::Orbit)?, *frame))
    }
}

impl<T: Scalar> Formula<T> for Kepler<T> {
    const ASKS_FORMER: bool = true;
    fn path(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> {
        let (FieldPath::Orbit(orbit, frame), _) = self.spans.at(at) else { return Err(Error::Path) };
        // as in Orekit the derivatives of the date of the orbit are left out here, and are there twice in the date of the result (finding F414)
        let epoch = orbit.at.date;
        let moved = orbit.shifted_exact(at.date.since_exact(epoch)).and_then(|orbit| orbit.shifted_by(at.since_epoch(epoch).addendum()));
        Ok(FieldPath::Orbit(moved.ok().ok_or(Error::Orbit)?, *frame))
    }
    fn mass(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.spans.at(at).1) }

    /// The attraction of the central body stays what it was.
    fn reset(&mut self, _: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> {
        let path = Self::fixed(&state.path, self.mu)?;
        self.spans = FieldSpans::always((path.clone(), state.mass));
        Ok(FieldState { path, mass_rate: T::ZERO, ..state.clone() })
    }
    fn reset_from(&mut self, _: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>, forward: bool) -> Result<Option<FieldState<T>>, Error> {
        let new = (state.path.clone(), state.mass);
        if forward { self.spans.change_after(state.path.at(), new, false); } else { self.spans.change_before(state.path.at(), new, false); }
        Ok(None)
    }
}

impl<'t, 'l, T: Scalar> Analytical<'t, 'l, T, Kepler<T>> {
    /// From an orbit in an inertial frame on, with the axes of that frame as attitude and 1000 kg.
    pub fn kepler(tree: &'t FieldTree<'t, T>, orbit: FieldOrbit<T>, frame: Frame) -> Result<Self, Error> {
        let mu = orbit.mu;
        Self::kepler_with(tree, orbit, frame, AlongFrame(frame), mu, T::from(DEFAULT_MASS))
    }

    /// The same with an attitude law, another attraction of the central body than that of the orbit, and a mass (kg).
    pub fn kepler_with(tree: &'t FieldTree<'t, T>, orbit: FieldOrbit<T>, frame: Frame, law: impl FieldLaw<T> + 'l, mu: T, mass: T) -> Result<Self, Error> {
        let path = FieldPath::on_orbit(tree.plain(), orbit, frame)?;
        let attitude = law.attitude(tree, &path, &path.at(), frame)?;
        let state = FieldState::new(tree.plain(), Kepler::fixed(&path, mu)?, attitude, mass)?;
        Ok(Self::with(tree, Kepler { mu, spans: FieldSpans::always((state.path.clone(), mass)) }, Arc::new(law), state))
    }
}
