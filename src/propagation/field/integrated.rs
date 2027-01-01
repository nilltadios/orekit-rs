//! A numerical propagation that has been stored, to be asked again at any date between its ends (`FieldIntegratedEphemeris`).
use super::formula::{Analytical, Formula};
use super::numerical::Model;
use super::ode::{Point, Stretch};
use super::{Error, Extra, FieldLaw, FieldPath, FieldState, Orekit};
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::time::FieldEpoch;
use std::cell::Cell;
use std::rc::Rc;
use std::sync::Arc;

/// How far (s) outside of its ends it can be asked.
const BEYOND: f64 = 1.0;

/// All steps of an integration (`FieldDenseOutputModel`).
#[derive(Clone)]
pub(super) struct Steps<T> { pub steps: Vec<Stretch<T>>, pub forward: bool,
    /// Where the last answer was found, from where the next search starts. At the end of a step two of them have an answer, with other last digits, so this counts.
    pub index: Cell<usize> }

impl<T: Scalar> Steps<T> {
    /// Whether a time is before a step (-1), in it (0) or after it.
    fn locate(&self, t: f64, step: &Stretch<T>) -> i32 {
        let (since, left) = (t - step.from.t.value(), t - step.to.t.value());
        let (since, left) = if self.forward { (since, left) } else { (-since, -left) };
        if since < 0.0 { -1 } else { i32::from(left > 0.0) }
    }

    fn at(&self, time: T) -> Option<Rc<Point<T>>> {
        let t = time.value();
        let middle = |k: usize| { let s = &self.steps[k]; (s.from.t.value() + s.to.t.value()) * 0.5 };
        let found = |k: usize| { self.index.set(k); Some(self.steps[k].at(time)) };
        let (mut low, mut high) = (0, self.steps.len().checked_sub(1)?);
        let (mut t_low, mut t_high) = (middle(low), middle(high));
        if self.locate(t, &self.steps[low]) <= 0 { return found(low); }
        if self.locate(t, &self.steps[high]) >= 0 { return found(high); }
        while high - low > 5 {
            let k = self.index.get();
            match self.locate(t, &self.steps[k]) {
                0 => return found(k),
                -1 => (high, t_high) = (k, middle(k)),
                _ => (low, t_low) = (k, middle(k)),
            }
            // a parabola through the middles of three steps
            let half = usize::midpoint(low, high);
            let t_half = middle(half);
            let guess = if (t_half - t_low).abs() - 1e-6 < 0.0 || (t_high - t_half).abs() - 1e-6 < 0.0 { half as i32 } else {
                let (d12, d23, d13) = (t_high - t_half, t_half - t_low, t_high - t_low);
                let (dt1, dt2, dt3) = (t - t_high, t - t_half, t - t_low);
                ((dt2 * dt3 * d23 * high as f64 - dt1 * dt3 * d13 * half as f64 + dt1 * dt2 * d12 * low as f64) / (d12 * d23 * d13)).round_ties_even() as i32
            };
            let least = (low + 1).max((9 * low + high) / 10) as i32;
            let most = (high - 1).min((low + 9 * high) / 10) as i32;
            self.index.set(if guess < least { least } else { guess.min(most) } as usize);
        }
        found((low..=high).find(|&k| self.locate(t, &self.steps[k]) <= 0)?)
    }
}

/// The motion as it was integrated.
#[derive(Clone)]
pub struct Integrated<'l, T: Scalar> {
    pub(super) model: Model<'l, T>, pub(super) steps: Steps<T>, pub(super) frame: Frame,
    /// The date that the times of the steps count from, that of the first step, and the earlier and the later end.
    pub(super) reference: FieldEpoch<T>, pub(super) start: FieldEpoch<T>, pub(super) span: [FieldEpoch<T>; 2],
    /// Another law that is given to it changes nothing, as in Orekit (finding F420).
    pub(super) law: Arc<dyn FieldLaw<T> + 'l>,
    /// Whether attitudes have their rate (finding F424).
    pub(super) spin: bool,
    /// Data of the initial state that nothing computes.
    pub(super) kept: Vec<(Arc<str>, Extra<T>)>,
}

impl<T: Scalar> Integrated<'_, T> {
    fn point(&self, at: &FieldEpoch<T>) -> Result<Rc<Point<T>>, Error> {
        let [min, max] = &self.span;
        let (before, after) = (at.is_before(&min.shifted(-BEYOND)), at.is_after(&max.shifted(BEYOND)));
        if before || after {
            let (message, gap) = if before { (Orekit::OutOfRangeEphemeridesDateBefore, min.since(at)) } else { (Orekit::OutOfRangeEphemeridesDateAfter, at.since(max)) };
            return Err(Error::new(message, [at.date.into(), min.date.into(), max.date.into(), gap.value().into()]));
        }
        self.steps.at(at.since(&self.start)).ok_or_else(|| Error::unchecked("the ephemeris has no steps"))
    }
}

impl<T: Scalar> Formula<T> for Integrated<'_, T> {
    fn frame(&self) -> Option<Frame> { Some(self.frame) }
    fn origin(&self) -> Option<FieldEpoch<T>> { Some(self.span[0]) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> { Ok(self.state(tree, &*self.law, at)?.path) }
    fn mass(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.state(tree, &*self.law, at)?.mass) }
    fn state(&self, tree: &FieldTree<'_, T>, _: &dyn FieldLaw<T>, at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        let point = self.point(at)?;
        let date = if at.since(&self.reference).value() == point.t.value() { *at } else { self.reference.shifted_by(point.t) };
        let mut state = self.model.told(tree, &*self.law, self.spin, self.frame, date, &point.y, Some(&point.slope))?;
        for (name, thing) in &self.kept { state.extra.put(name.clone(), thing.clone()); }
        Ok(state)
    }
    fn finish(&self, mut state: FieldState<T>) -> Result<FieldState<T>, Error> {
        if self.model.has_more() { let point = self.point(&crate::time::Dated::at(&state))?; self.model.more(&mut state, &point.y, Some(&point.slope)); }
        Ok(state)
    }
}

impl<T: Scalar> Analytical<'_, '_, T, Integrated<'_, T>> {
    /// The earlier and the later end of the propagation that it knows.
    pub fn ends(&self) -> [FieldEpoch<T>; 2] { self.formula().span }
}
