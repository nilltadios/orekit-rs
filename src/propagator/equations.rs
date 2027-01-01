//! Numbers that are integrated beside the motion: the counterpart of `AdditionalDerivativesProvider` and `CombinedDerivatives`.
use crate::errors::Error;
use crate::analytical::flight::no_matrices;
use super::common::Common;
use super::{State, no_numbers, unknown_numbers};
use crate::attitude::Motion;
use crate::propagation::observed::{Flow, Jump, Load, Turned};
use crate::propagation::Parameter;
use crate::time::Epoch;
use std::collections::VecDeque;
use std::sync::Arc;

/// Numbers under a name that a propagator integrates beside the motion, in the steps that it takes for the motion alone. The initial state must have them.
pub trait Equations: Send + Sync {
    fn name(&self) -> &str;
    /// How many numbers there are.
    fn dimension(&self) -> usize;
    /// Before each integration, with the state at its start. That has no rates yet.
    fn begin(&self, _initial: &State, _target: Epoch) -> Result<(), Error> { Ok(()) }
    /// Whether something that this needs is still missing in the state, such as the rates of other numbers. The others get their turn then, and this one is asked again; if all that are left
    /// wait, their numbers do not change.
    fn waits(&self, _state: &State) -> bool { false }
    /// How the numbers change. The state has all numbers, the rates of the motion as the forces alone make them, and those of the equations that had their turn before. It has mean elements in a
    /// propagation of these.
    fn rates(&self, state: &State) -> Result<Rates, Error>;
}

/// How numbers change (per second), and what is added to the rates of the motion: of position and velocity, or of the elements that are integrated, and of the mass. There may be fewer than seven of
/// these, or none.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Rates { pub own: Vec<f64>, pub motion: Vec<f64> }

impl From<Vec<f64>> for Rates { fn from(own: Vec<f64>) -> Self { Self { own, motion: Vec::new() } } }

/// Something that is integrated beside the motion.
#[derive(Clone)]
pub(super) enum Companion<'a> {
    Own(Arc<dyn Equations + 'a>),
    /// A state transition matrix, by rows.
    Matrix(Arc<str>),
    /// How the motion changes with a parameter, whose matrix comes before it.
    Column { name: Arc<str>, parameter: Parameter },
}

impl Companion<'_> {
    pub fn name(&self) -> &str { match self { Self::Own(e) => e.name(), Self::Matrix(name) | Self::Column { name, .. } => name } }
    pub fn dimension(&self) -> usize { match self { Self::Own(e) => e.dimension(), Self::Matrix(_) => 36, Self::Column { .. } => 6 } }
    /// The columns of a matrix always come after it, and so never wait for it as in Orekit.
    fn waits(&self, state: &State) -> bool { match self { Self::Own(e) => e.waits(state), _ => false } }
}

/// Several of these, one after the other in one row of numbers.
pub(super) type All<'a> = [Companion<'a>];

/// The parameters of all columns.
pub(super) fn parameters(all: &All) -> Vec<Parameter> {
    let mut found = Vec::new();
    for e in all { if let Companion::Column { parameter, .. } = e && !found.contains(parameter) { found.push(*parameter); } }
    found
}

/// Each with the place of its numbers.
pub(super) fn places<'x, 'a>(all: &'x All<'a>) -> impl Iterator<Item = (&'x Companion<'a>, std::ops::Range<usize>)> {
    all.iter().scan(0, |from, e| { let start = *from; *from += e.dimension(); Some((e, start..*from)) })
}

/// The numbers of a state.
pub(super) fn numbers(all: &All, state: &State) -> Result<Vec<f64>, Error> {
    let mut row = Vec::new();
    for e in all { row.extend(state.data.get(e.name()).ok_or_else(|| unknown_numbers(e.name()))?.get(..e.dimension()).ok_or_else(|| no_numbers(e.name()))?); }
    Ok(row)
}

/// The equations of a propagator during one integration.
pub(super) struct Company<'x, 'a> { pub common: &'x Common<'a>, pub start: Epoch, pub see: &'x See<'x>, pub parameters: &'x [Parameter],
    /// Whether forces see an attitude without its rate.
    pub still: bool }

/// Makes a state without further numbers from a time and what is integrated, and from its rates if they are known.
pub(super) type See<'x> = dyn Fn(f64, &[f64; 7], Option<&[f64; 7]>, Turned) -> Result<State, Error> + 'x;

impl Load for Company<'_, '_> {
    fn begin(&mut self, end: f64, y: &[f64; 7], x: &[f64]) -> Result<(), Error> {
        let mut first = (self.see)(0.0, y, None, Turned::Whole)?;
        if self.common.still.get() { first.attitude = Motion::still(self.common.rotation_alone(first.date, first.path)?); }
        // the motion comes first, and has a state without these numbers
        self.common.complete(first.clone())?;
        let first = self.common.whole(first, [x, &[]])?;
        self.common.integrated.iter().try_for_each(|e| if let Companion::Own(e) = e { e.begin(&first, self.start.shifted(end)) } else { Ok(()) })
    }

    fn slope(&mut self, t: f64, y: &[f64; 7], motion: &mut [f64; 7], x: &[f64], out: &mut [f64], flow: Option<Flow>) -> Result<(), Error> {
        // others look at the whole attitude before they know any acceleration, and that alone can fail by rounding
        if !self.still { (self.see)(t, y, None, Turned::Whole)?; }
        let seen = (self.see)(t, y, Some(motion), Turned::Whole);
        // the motion came first, and has no use for the rate of the attitude, nor for the acceleration, which it does not know yet
        self.common.still.set(self.still && seen.is_err() && (self.see)(t, y, None, Turned::Still).is_err());
        let mut state = self.common.whole(seen?, [x, &[]])?;
        let mut left: VecDeque<_> = places(&self.common.integrated).collect();
        let mut waited = 0;
        while let Some((e, place)) = left.pop_front() {
            if e.waits(&state) {
                left.push_back((e, place));
                waited += 1;
                if waited >= left.len() { break; }
                continue;
            }
            waited = 0;
            let (own, flow) = (&x[place.clone()], flow.as_ref().ok_or_else(no_matrices));
            let e = match e {
                Companion::Own(e) => e,
                Companion::Matrix(name) => {
                    flow?.matrix(own, &mut out[place.clone()]);
                    state.rates.put(name.clone(), &out[place]);
                    continue;
                }
                Companion::Column { name, parameter, .. } => {
                    flow?.column(self.parameters.iter().position(|p| p == parameter), own, &mut out[place.clone()]);
                    state.rates.put(name.clone(), &out[place]);
                    continue;
                }
            };
            let Rates { own, motion: more } = e.rates(&state)?;
            let count = place.len();
            if own.len() < count || more.len() > 7 { return Err(no_numbers(e.name())); }
            out[place].copy_from_slice(&own[..count]);
            state.rates.put(e.name(), own);
            for (rate, more) in motion.iter_mut().zip(more) { *rate += more; }
        }
        Ok(())
    }

    fn adopt(&self, new: &State) -> Result<Vec<f64>, Error> { numbers(&self.common.integrated, new) }

    /// As in Orekit this holds for the matrices that were asked for last.
    fn jump(&self, jump: &Jump, x: &mut [f64]) {
        let Some(wanted) = &self.common.wanted else { return };
        for (e, place) in places(&self.common.integrated) {
            match e {
                Companion::Matrix(name) if **name == *wanted.name => jump.change(&mut x[place], 6),
                Companion::Column { name, .. } if wanted.columns.iter().any(|c| **name == *c.name) => jump.change(&mut x[place], 1),
                _ => {}
            }
        }
    }
}
