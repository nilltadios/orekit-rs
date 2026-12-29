//! Gravitation with derivatives: harmonics of any degree and order, tides, other bodies, and small effects of relativity and of accelerated frames.
use super::super::numerical::{Force, Push};
use super::super::{Celestial, Error, FieldState, Whereabouts};
use crate::coordinates::{StampedPlace, Triple};
use crate::frames::{Chain, Earth, FieldStaticTransform, FieldTransform, FieldTree, Frame, StaticTransform};
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::propagation::gravity::{Gravity, GravityWork, HessianWork};
use crate::propagation::C2;
use crate::tides::{TideWork, Tides};
use crate::time::Dated;
use std::cell::RefCell;
use std::array::from_fn;

pub(super) fn place<T: Scalar>(state: &FieldState<T>) -> Result<StampedPlace<T>, Error> { state.path.stamped().ok_or(Error::Orbit) }
pub(super) fn position<T: Scalar>(state: &FieldState<T>) -> Result<Triple<T>, Error> { state.path.position().ok_or(Error::Orbit) }

/// Whether these are the first variables of a `Gradient`, as at the start of a propagation with the derivatives by the state. Orekit then takes other ways.
pub(super) fn are_variables<T: Scalar>(numbers: &[T]) -> bool {
    T::GRADIENT && T::COUNT > numbers.len() && numbers.iter().enumerate().all(|(i, x)| (1..T::COUNT).all(|k| x.nth(k) == f64::from(u8::from(k == i + 1))))
}

/// The gravity field of a body beside its attraction as a point, in the frame that turns with it (`HolmesFeatherstoneAttractionModel`).
#[derive(Clone, Debug)]
pub struct Harmonics { field: Gravity, frame: Frame, work: RefCell<(GravityWork, HessianWork)> }

impl Harmonics { pub fn new(field: Gravity, frame: Frame) -> Self { Self { field, frame, work: RefCell::default() } } }

impl<T: Scalar> Force<T> for Harmonics {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        Ok(Some(pull(tree, state, self.frame, &self.field, self.field.coefficients(), &mut self.work.borrow_mut())?.into()))
    }
}

/// The tides of the Earth (`SolidTides` and `OceanTides`). Their coefficients have no derivatives by the date, as in Orekit. `frame` turns with the Earth.
#[derive(Clone)]
pub struct Raised<'a> { tides: Tides<'a>, frame: Frame, work: RefCell<(TideWork, (GravityWork, HessianWork))> }

impl<'a> Raised<'a> { pub fn new(tides: Tides<'a>, frame: Frame) -> Self { Self { tides, frame, work: RefCell::default() } } }

impl<T: Scalar> Force<T> for Raised<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let earth: &Earth = self.tides.earth;
        let date = state.at().date;
        let e = earth.eop.at(date);
        let (tides, work) = &mut *self.work.borrow_mut();
        self.tides.update(date, &e, earth.gcrf_to_itrf_with(date, &e, None).rotation, tides);
        let mut sum = None;
        for (field, coefficients) in self.tides.fields(tides) {
            let a = pull(tree, state, self.frame, field, coefficients, work)?;
            sum = Some(sum.map_or(a, |sum| sum + a));
        }
        Ok(sum.map(Push::from))
    }
}

fn pull<T: Scalar>(tree: &FieldTree<'_, T>, state: &FieldState<T>, frame: Frame, field: &Gravity, coefficients: &[[f64; 2]], work: &mut (GravityWork, HessianWork)) -> Result<Triple<T>, Error> {
    let (p, at) = (position(state)?, state.at());
    if at.has_zero_field() && are_variables(&p.0) {
        let back: StaticTransform = tree.plain().transform(frame, state.frame(), at.date);
        let there = back.inverse();
        let (a, jacobian) = field.acceleration_and_jacobian(field.mu, coefficients, there.position(p.plain()), &mut work.0, &mut work.1);
        let a = back.rotation.apply(a);
        let r = there.rotation.matrix();
        let half: [[f64; 3]; 3] = from_fn(|i| from_fn(|j| r[0][i] * jacobian[0][j] + r[1][i] * jacobian[1][j] + r[2][i] * jacobian[2][j]));
        return Ok(Triple(from_fn(|i| {
            let mut c = T::from([a.x, a.y, a.z][i]);
            for j in 0..3 { c.set_nth(j + 1, half[i][0] * r[0][j] + half[i][1] * r[1][j] + half[i][2] * r[2][j]); }
            c
        })));
    }
    let Some(back) = tree.change::<FieldStaticTransform<T>>(frame, state.frame(), &at)? else { return Ok(field.field_acceleration(coefficients, p)) };
    Ok(back.vector(field.field_acceleration(coefficients, back.inverse().position(p))))
}

/// The attraction of another body with a gravitational parameter (m³/s²), and what of it counts.
#[derive(Clone, Copy)]
pub struct Attraction<'e> { pub body: Celestial<'e>, pub gm: f64, pub seen: Seen }

/// Where the frame of the motion is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Seen {
    /// It falls with the central body (`ThirdBodyAttraction`).
    Falling,
    /// It does not fall (`SingleBodyAbsoluteAttraction`).
    Alone,
    /// It moves with the body (`SingleBodyRelativeAttraction`).
    With,
}

impl<T: Scalar> Force<T> for Attraction<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let (p, at, gm) = (position(state)?, state.at(), T::from(self.gm));
        Ok(Some(match self.seen {
            Seen::Falling => {
                let body = self.body.position_at(tree, &at, state.frame())?;
                let (central, sight) = (body.norm_sq(), body - p);
                let r2 = sight.norm_sq();
                Triple::sum([(r2 * r2.sqrt()).inverse() * gm, -((central * central.sqrt()).inverse() * gm)], [sight, body])
            }
            Seen::Alone => {
                let sight = self.body.position_at(tree, &at, state.frame())? - p;
                let r2 = sight.norm_sq();
                sight.by(gm / (r2 * r2.sqrt()))
            }
            Seen::With => {
                let body = self.body.stamped_at(tree, &at, state.frame())?.place;
                let sight = body.position - p;
                sight.unit().ok_or(Error::Path)?.by(gm / sight.norm_sq()) + body.acceleration
            }
        }.into()))
    }
}

/// The curvature of space by the central body (`Relativity`), given its attraction (m³/s²).
#[derive(Clone, Copy, Debug)]
pub struct Schwarzschild(pub f64);

impl<T: Scalar> Force<T> for Schwarzschild {
    fn push(&self, _: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let (place, gm) = (place(state)?.place, T::from(self.0));
        let (p, v) = (place.position, place.velocity);
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        Ok(Some(Triple::sum([r.inverse() * 4.0 * gm - v.norm_sq(), p.dot(v) * 4.0], [p, v]).scale((r2 * r * C2).inverse() * gm).into()))
    }
}

/// The dragging of space by the turning Earth (`LenseThirringRelativity`), given its attraction and the frame that turns with it.
#[derive(Clone, Copy, Debug)]
pub struct Dragging { pub gm: f64, pub frame: Frame }

impl<T: Scalar> Force<T> for Dragging {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let place = place(state)?.place;
        let (p, v) = (place.position, place.velocity);
        let r = p.norm();
        let r2 = r.square();
        let pole = tree.change::<FieldStaticTransform<T>>(self.frame, state.frame(), &state.at())?.map_or_else(|| Triple::fixed(Vector3::PLUS_K), |t| t.vector_fixed(Vector3::PLUS_K));
        // angular momentum of the Earth per unit of mass
        let j = pole.times(9.8e8);
        Ok(Some(Triple::sum([p.dot(j) * 3.0 / r2, T::ONE], [p.cross(v), v.cross(j)]).scale(T::from(self.gm) * 2.0 / (r2 * r * C2)).into()))
    }
}

/// The curvature of space by the Sun (`DeSitterRelativity`), given its attraction, the Earth, and the inertial frame of the Sun, whose axes are those of its equator.
#[derive(Clone, Copy)]
pub struct Carried<'e> { pub gm: f64, pub earth: Celestial<'e>, pub sun: Frame }

impl<T: Scalar> Force<T> for Carried<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let v = place(state)?.place.velocity;
        let earth = self.earth.stamped_at(tree, &state.at(), self.sun)?.place;
        let r = earth.position.norm();
        let r3 = r * r * r;
        Ok(Some(earth.velocity.cross(earth.position).cross(v).by(T::from(self.gm) * -3.0 / (r3 * C2)).into()))
    }
}

/// What the frame of the motion adds since it is not this inertial one (`InertialForces`).
#[derive(Clone, Copy, Debug)]
pub struct Inertia(pub Frame);

impl<T: Scalar> Force<T> for Inertia {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let FieldTransform { place: origin, turn } = tree.transform(self.0, state.frame(), &state.at())?;
        let (p, v) = (position(state)?, state.path.velocity().ok_or(Error::Orbit)?);
        let own = Triple::sum_of([2.0, 1.0, 1.0], [turn.rate.cross(v), turn.rate.cross(turn.rate.cross(p)), turn.acceleration.cross(p)]);
        Ok(Some((turn.rotation.apply(origin.acceleration) - own).into()))
    }
}
