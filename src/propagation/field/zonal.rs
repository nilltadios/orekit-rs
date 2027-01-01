//! Motion around a flattened body by formulas for mean elements with derivatives: what `FieldEcksteinHechlerPropagator` and `FieldBrouwerLyddanePropagator` have in common.
use super::formula::{Analytical, Formula};
use super::{Error, FieldLaw, FieldPath, FieldState, Orekit};
use crate::analytical::Zonal;
use crate::frames::{FieldTree, Frame};
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use crate::orbits::field::{normalize_angle, Element, FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, FieldEpoch, FieldSpans};
use std::f64::consts::PI;
use std::sync::Arc;

/// What a theory says about one set of mean elements.
pub trait Theory<T: Scalar>: Clone {
    /// The elements that its mean orbits have.
    const VARIABLES: Variables;
    /// The variables of the mean orbit that is found for an osculating one in these.
    fn mean_variables(osculating: Variables) -> Variables;
    /// How often the search for mean elements may try.
    const TRIES: u32;
    /// As Orekit calls it in messages.
    const NAME: &str;
    /// With the drag term M2 (rad/s²), if the theory has one.
    fn new(mean: FieldOrbit<T>, field: &Zonal, mu: T, m2: T) -> Result<Self, Error>;
    /// The osculating orbit in the elements of the theory.
    fn osculating(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error>;
    /// The orbit of the satellite at a date.
    fn orbit(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error>;
}

/// How a satellite moves by a theory.
#[derive(Clone, Debug)]
pub struct Averaged<T, M> { field: Zonal, mu: T, m2: T, spans: FieldSpans<(M, Frame, T), T> }

impl<T: Scalar, M: Theory<T>> Averaged<T, M> {
    /// The theory for a mean orbit in any variables.
    fn theory(mean: &FieldOrbit<T>, field: &Zonal, mu: T, m2: T) -> Result<M, Error> { M::new(mean.convert(M::VARIABLES)?, field, mu, m2) }

    fn span(field: &Zonal, mu: T, m2: T, path: &FieldPath<T>, mass: T, is_mean: bool) -> Result<(M, Frame, T), Error> {
        let FieldPath::Orbit(orbit, frame) = path else { return Err(Orekit::UndefinedOrbit.into()) };
        // the derivatives of attraction and drag do not take part in the search
        let mean = if is_mean { orbit.clone() } else { Self::mean_of(orbit, &Zonal { mu: mu.value(), ..*field }, m2.value())? };
        Ok((Self::theory(&mean, field, mu, m2)?, *frame, mass))
    }

    /// From a state whose orbit is first converted to the elements of the theory.
    fn whole_span(field: &Zonal, mu: T, m2: T, state: &FieldState<T>, is_mean: bool) -> Result<(M, Frame, T), Error> {
        let FieldPath::Orbit(orbit, frame) = &state.path else { return Err(Orekit::UndefinedOrbit.into()) };
        Self::span(field, mu, m2, &FieldPath::Orbit(orbit.convert(M::VARIABLES)?, *frame), state.mass, is_mean)
    }

    /// The mean orbit of an osculating one.
    pub fn mean_of(osculating: &FieldOrbit<T>, field: &Zonal, m2: f64) -> Result<FieldOrbit<T>, Error> {
        above(osculating, field.radius)?;
        let mu = T::from(field.mu);
        let mean = settle(M::NAME, osculating, 1.0e-13, M::TRIES, |mean| Self::theory(mean, field, mu, T::from(m2))?.osculating(&mean.at, mu))?;
        mean.convert(M::mean_variables(osculating.variables))
    }

    /// The osculating orbit in the elements of the theory.
    pub fn osculating(&self, at: &FieldEpoch<T>) -> Result<FieldOrbit<T>, Error> { self.spans.at(at).0.osculating(at, self.mu) }
}

/// Theories do not work for orbits that are smaller than the central body.
pub(super) fn above<T: Scalar>(orbit: &FieldOrbit<T>, radius: f64) -> Result<(), Error> {
    let a = orbit.semi_major_axis().value();
    if a < radius { Err(Error::new(Orekit::TrajectoryInsideBrillouinSphere, [a.into()])) } else { Ok(()) }
}

/// The mean orbit from which a theory gives this one, found step by step (`FixedPointConverter`). The search ends by the values alone, so that the derivatives can be behind.
pub(super) fn settle<T: Scalar>(name: &str, osculating: &FieldOrbit<T>, tolerance: f64, tries: u32, theory: impl Fn(&FieldOrbit<T>) -> Result<FieldOrbit<T>, Error>) -> Result<FieldOrbit<T>, Error> {
    let elements = |orbit: &FieldOrbit<T>| {
        use Element::*;
        let mut all = [T::ZERO; 6];
        for (x, element) in all.iter_mut().zip([SemiMajorAxis, Ex, Ey, Hx, Hy, Longitude(Anomaly::True)]) { *x = orbit.get(element)?; }
        Ok::<_, Error>(all)
    };
    let target = elements(osculating)?;
    let [a, ex, ey, hx, hy, _] = target;
    let size = |x: T, y: T| ((x.hypot(y) + 1.0) * tolerance).value();
    let limits = [(Real::abs(a) * tolerance).value(), size(ex, ey), size(ex, ey), size(hx, hy), size(hx, hy), PI * tolerance];
    let (mut now, mut mean) = (target, osculating.clone());
    for _ in 0..tries {
        let updated = elements(&theory(&mean)?)?;
        let mut gaps: [T; 6] = std::array::from_fn(|i| target[i] - updated[i]);
        gaps[5] = normalize_angle(gaps[5], T::ZERO);
        if gaps.iter().zip(limits).all(|(gap, limit)| gap.value().abs() < limit) { return Ok(mean); }
        for (x, gap) in now.iter_mut().zip(gaps) { *x = *x + gap; }
        mean = FieldOrbit::new(FieldElements { variables: Variables::Equinoctial(Anomaly::True), values: now }, osculating.at, osculating.mu)?;
    }
    Err(Error::new(Orekit::UnableToComputeMeanParameters, [name.into(), (tries + 1).into()]))
}

impl<T: Scalar, M: Theory<T>> Formula<T> for Averaged<T, M> {
    fn path(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> {
        let (model, frame, _) = self.spans.at(at);
        Ok(FieldPath::Orbit(model.orbit(at, self.mu)?, *frame))
    }
    fn mass(&self, _: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.spans.at(at).2) }
    fn takes_at_once(&self) -> bool { true }
    fn reset(&mut self, _: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> {
        self.spans = FieldSpans::always(Self::whole_span(&self.field, self.mu, self.m2, state, false)?);
        Ok(state.clone())
    }
    fn reset_from(&mut self, _: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, state: &FieldState<T>, forward: bool) -> Result<Option<FieldState<T>>, Error> {
        let new = Self::span(&self.field, self.mu, self.m2, &state.path, state.mass, false)?;
        if forward { self.spans.change_after(state.path.at(), new, false); } else { self.spans.change_before(state.path.at(), new, false); }
        Ok(None)
    }
}

impl<'t, 'l, T: Scalar, M: Theory<T>> Analytical<'t, 'l, T, Averaged<T, M>> {
    /// From an orbit in an inertial frame on, which is the osculating one, or the mean one if `is_mean`. The attraction `mu` counts with its derivatives, that of `field` not at all.
    #[allow(clippy::too_many_arguments)]
    pub fn averaged(tree: &'t FieldTree<'t, T>, orbit: FieldOrbit<T>, frame: Frame, law: impl FieldLaw<T> + 'l, field: Zonal, mu: T, m2: T, mass: T, is_mean: bool) -> Result<Self, Error> {
        let path = FieldPath::on_orbit(tree.plain(), orbit, frame)?;
        let attitude = law.attitude(tree, &path, &path.at(), frame)?;
        let state = FieldState::new(tree.plain(), path, attitude, mass)?;
        let spans = FieldSpans::always(Averaged::whole_span(&field, mu, m2, &state, is_mean)?);
        Ok(Self::with(tree, Averaged { field, mu, m2, spans }, Arc::new(law), state))
    }
}
