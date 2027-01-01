//! Drag and empirical accelerations with derivatives.
use super::super::numerical::{Force, Push};
use super::super::events::Detector;
use super::super::{measures, Error, FieldLaw, FieldState};
use super::craft::{blown, Looks};
use super::gravity::{are_variables, position};
use crate::atmosphere::{gradient::field_wind, msis::Seasons, Atmosphere};
use crate::coordinates::Triple;
use crate::ellipsoid::Ellipsoid;
use crate::forces::{Direction, Empirical, Hulls};
use crate::frames::{Earth, FieldKinematicTransform, FieldStaticTransform, FieldTree, Frame, FullTransform, Spin, StaticTransform, Tree};
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::time::{Dated, Epoch, FieldEpoch};
use std::cell::RefCell;
use std::sync::Arc;

fn nothing(date: Epoch) -> Error { Error::refused(format!("there is no drag coefficient or no density at {date:?}")) }

/// Drag by any model of the air (`DragForce`, `TimeSpanDragForce`). The frame `ground` turns with the Earth and its air.
pub struct Air<'a> { pub atmosphere: Atmosphere<'a>, pub earth: &'a Earth, pub ellipsoid: Ellipsoid, pub ground: Frame, pub hulls: Hulls<'a>, pub looks: Looks,
    /// Whether the derivatives of the density by the state itself are differences over a metre, as Orekit has them unless told otherwise.
    pub differences: bool, pub seasons: RefCell<Seasons> }

impl Air<'_> {
    /// Where the numbers have the derivatives by the state itself, Orekit takes only those by the position, at the date without derivatives.
    fn density<T: Scalar>(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<T, Error> {
        let (p, at) = (position(state)?, state.at());
        let by_state = matches!(T::COUNT, 7..=9) && {
            let v = state.path.velocity()?;
            let [[a, b, c], [d, e, f]] = [p.0, v.0];
            are_variables(&[a, b, c, d, e, f])
        };
        let when: FieldEpoch<T> = if by_state { at.date.into() } else { at };
        let to_earth: FieldStaticTransform<T> = tree.transform(Tree::GCRF, self.ground, &when)?;
        let fixed = if by_state || matches!(self.atmosphere, Atmosphere::HarrisPriester { .. }) {
            if state.frame() == self.ground { p } else { tree.plain().transform::<StaticTransform>(state.frame(), self.ground, at.date).field_position(p) }
        } else { tree.position(state.frame(), self.ground, &when, p)? };
        if by_state && self.differences {
            // as far as the density changes over a metre along each axis of the ground
            let Triple([x, y, z]) = fixed;
            let here = fixed.plain();
            let turn = tree.plain().transform::<FullTransform>(Tree::GCRF, self.ground, at.date).turn;
            let density = |p: Vector3| self.atmosphere.density(self.earth, &self.ellipsoid, at.date, p, &Spin { rotation: turn.rotation, rate: turn.rate }, &mut self.seasons.borrow_mut());
            let value = density(here)?;
            if value.is_nan() { return Err(nothing(at.date)); }
            let mut slopes = [0.0; 3];
            for (slope, axis) in slopes.iter_mut().zip([Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K]) { *slope = (density(here + axis)? - value) / 1.0; }
            if slopes.iter().any(|s| s.is_nan()) { return Err(nothing(at.date)); }
            let mut rho = T::from(value);
            for k in 1..4 { rho.set_nth(k, slopes[0] * x.nth(k) + slopes[1] * y.nth(k) + slopes[2] * z.nth(k)); }
            return Ok(rho);
        }
        let rho = self.atmosphere.field_density(self.earth, &self.ellipsoid, &when, fixed, &to_earth, &mut self.seasons.borrow_mut())?;
        Ok(if by_state { rho } else { rho.addendum() + rho.value() })
    }
}

impl<T: Scalar> Force<T> for Air<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let at = state.at();
        let density = self.density(tree, state)?;
        let from_ground: FieldKinematicTransform<T> = tree.transform(self.ground, state.frame(), &at)?;
        let wind = field_wind(&from_ground, position(state)?) - state.path.velocity()?;
        let (hull, numbers) = self.hulls.taken(at.date).ok_or_else(|| nothing(at.date))?;
        Ok(Some(blown(hull, numbers, &self.looks, tree, state, density, wind)?.into()))
    }
    fn switches(&self) -> Vec<Detector<'_, T>> { measures::corners(self.hulls.borders()).into_iter().collect() }
}

/// An acceleration that stands for what no model explains (`ParametricAcceleration`, `TimeSpanParametricAcceleration`), along a direction in the inertial frame of the motion or in the axes of the
/// satellite, or in those by another law.
pub struct Assumed<'l, T> { sizes: Empirical, law: Option<Arc<dyn FieldLaw<T> + 'l>> }

impl<'l, T: Scalar> Assumed<'l, T> {
    pub fn new(sizes: Empirical) -> Self { Self { sizes, law: None } }
    /// In the axes by another law, instead of that which the direction has.
    pub fn turned(self, law: impl FieldLaw<T> + 'l) -> Self { Self { law: Some(Arc::new(law)), ..self } }
}

impl<T: Scalar> Force<T> for Assumed<'_, T> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let direction = match (&self.sizes.direction, &self.law) {
            (Direction::Inertial(u), None) => Triple::fixed(*u),
            (Direction::Satellite(u), None) => state.attitude.stamped.turn.rotation.apply_inverse_fixed(*u),
            (Direction::Inertial(u) | Direction::Satellite(u) | Direction::Following(u, _), Some(law)) => law.rotation(tree, &state.path, &state.at(), state.frame())?.apply_inverse_fixed(*u),
            (Direction::Following(..), None) => return Err(Error::refused("this law is only known without derivatives")),
        };
        Ok(Some(direction.by(self.sizes.field_size(&state.at())).into()))
    }
}
