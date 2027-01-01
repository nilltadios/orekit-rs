//! Two-line elements with derivatives, as `FieldTLEPropagator`.
use super::formula::{Analytical, Formula};
use super::laws::AlongFrame;
use super::state::DEFAULT_MASS;
use super::zonal::settle;
use super::{Error, FieldLaw, FieldPath, FieldState};
use crate::analytical::Rejected;
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, FieldEpoch, FieldSpans};
use crate::tle::{FieldSgp4, FieldTle, Tle, MU};
use std::sync::Arc;

/// A satellite that moves by SGP4 or SDP4: elements and mass, which a new state changes.
#[derive(Clone, Debug)]
pub struct Elements<T> { teme: Frame, bstar: T, spans: FieldSpans<(FieldSgp4<T>, T), T> }

impl<T: Scalar> FieldTle<T> {
    /// Mean elements as those of a two-body orbit around the Earth of the model.
    pub fn from_orbit(mean: &FieldOrbit<T>, bstar: T) -> Option<Self> {
        let orbit = mean.convert(Variables::Keplerian(Anomaly::Mean)).ok()?;
        let [_, e, i, pa, raan, _] = orbit.elements().values;
        Some(Self { at: orbit.at, mean_motion: orbit.mean_motion(), e, i, pa, raan, mean_anomaly: orbit.angle(Anomaly::Mean).ok()?, bstar }.normalized())
    }

    /// The elements for which the model gives this orbit at its date, found step by step without drag. The search ends by the values alone, so that the derivatives can be behind.
    pub fn from_osculating(tree: &FieldTree<'_, T>, teme: Frame, path: &FieldPath<T>, bstar: T) -> Result<Self, Error> {
        let FieldPath::Orbit(orbit, _) = path else { return Err(Error::Path) };
        if orbit.semi_major_axis().value() < Tle::RADIUS { return Err(Rejected::BelowReferenceRadius.into()); }
        let there = path.stamped_in(tree, teme)?;
        let start = FieldOrbit::from_place(Variables::Keplerian(Anomaly::Mean), there.place, there.at, T::from(MU)).ok().ok_or(Error::Orbit)?;
        let mean = settle(&start, Tle::SEARCH.tolerance, Tle::SEARCH.limit, |mean| {
            osculating(&FieldSgp4::new(Self::from_orbit(mean, T::ZERO).ok_or(Error::Orbit)?, tree.plain().utc()), &mean.at, T::ZERO)
        })?;
        Self::from_orbit(&mean, bstar).ok_or(Error::Orbit)
    }
}

pub(crate) fn osculating<T: Scalar>(model: &FieldSgp4<T>, at: &FieldEpoch<T>, bstar: T) -> Result<FieldOrbit<T>, Error> {
    let place = model.at(at, bstar).map_err(|_| Rejected::TooEccentric)?;
    FieldOrbit::from_place(Variables::Cartesian, place, *at, T::from(MU)).ok().ok_or(Error::Orbit)
}

impl<T: Scalar> Elements<T> {
    fn span(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<(FieldSgp4<T>, T), Error> {
        let former = &self.spans.values().next().expect("there is always one").0;
        // the choice between SGP4 and SDP4 was made for the first elements (finding F428)
        Ok((FieldSgp4::with(FieldTle::from_osculating(tree, self.teme, &state.path, former.tle().bstar)?, tree.plain().utc(), former.is_deep_space()), state.mass))
    }
    /// The elements in force at a date.
    pub fn tle(&self, at: &FieldEpoch<T>) -> &FieldTle<T> { self.spans.at(at).0.tle() }
}

impl<T: Scalar> Formula<T> for Elements<T> {
    fn frame(&self) -> Option<Frame> { Some(self.teme) }
    fn path(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> { Ok(FieldPath::Orbit(osculating(&self.spans.at(at).0, at, self.bstar)?, self.teme)) }
    fn mass(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.spans.at(at).1) }
    fn takes_at_once(&self) -> bool { true }
    fn reset(&mut self, tree: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> {
        self.spans = FieldSpans::always(self.span(tree, state)?);
        Ok(state.clone())
    }
    fn reset_from(&mut self, tree: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>, forward: bool) -> Result<Option<FieldState<T>>, Error> {
        let new = self.span(tree, state)?;
        if forward { self.spans.change_after(state.path.at(), new, false); } else { self.spans.change_before(state.path.at(), new, false); }
        Ok(None)
    }
}

impl<'t, 'l, T: Scalar> Analytical<'t, 'l, T, Elements<T>> {
    /// From two-line elements on, with the axes of TEME as attitude and 1000 kg.
    pub fn tle(tree: &'t FieldTree<'t, T>, tle: FieldTle<T>, teme: Frame) -> Result<Self, Error> { Self::tle_with(tree, tle, teme, AlongFrame(teme), T::from(DEFAULT_MASS)) }

    /// The same with an attitude law and a mass (kg). As in Orekit the derivatives of B* count in full for the initial state only: later one part of the drag has none (finding F426).
    pub fn tle_with(tree: &'t FieldTree<'t, T>, tle: FieldTle<T>, teme: Frame, law: impl FieldLaw<T> + 'l, mass: T) -> Result<Self, Error> {
        let (at, bstar) = (tle.at, tle.bstar);
        let model = FieldSgp4::new(tle, tree.plain().utc());
        let path = FieldPath::on_orbit(tree.plain(), osculating(&model, &at, bstar)?, teme)?;
        let attitude = law.attitude(tree, &path, &at, teme)?;
        let state = FieldState::new(tree.plain(), path, attitude, mass)?;
        Ok(Self::with(tree, Elements { teme, bstar: T::from(bstar.value()), spans: FieldSpans::always((model, mass)) }, Arc::new(law), state))
    }
}
