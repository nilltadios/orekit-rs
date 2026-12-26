//! Numbers that are integrated beside the motion: the counterpart of `AdditionalDerivativesProvider` and `CombinedDerivatives`.
use super::common::Common;
use super::{Error, State};
use crate::propagation::observed::Load;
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

/// Several equations, one after the other in one row of numbers.
pub(super) type All<'a> = [Arc<dyn Equations + 'a>];

/// Each with the place of its numbers.
pub(super) fn places<'x, 'a>(all: &'x All<'a>) -> impl Iterator<Item = (&'x Arc<dyn Equations + 'a>, std::ops::Range<usize>)> {
    all.iter().scan(0, |from, e| { let start = *from; *from += e.dimension(); Some((e, start..*from)) })
}

/// The numbers of a state.
pub(super) fn numbers(all: &All, state: &State) -> Result<Vec<f64>, Error> {
    let mut row = Vec::new();
    for e in all { row.extend(state.data.get(e.name()).and_then(|x| x.get(..e.dimension())).ok_or_else(|| Error::Numbers(e.name().into()))?); }
    Ok(row)
}

/// The equations of a propagator during one integration.
pub(super) struct Company<'x, 'a> { pub common: &'x Common<'a>, pub start: Epoch, pub see: &'x See<'x> }

/// Makes a state without further numbers from a time and what is integrated, and from its rates if they are known.
pub(super) type See<'x> = dyn Fn(f64, &[f64; 7], Option<&[f64; 7]>) -> Result<State, Error> + 'x;

impl Load for Company<'_, '_> {
    fn begin(&mut self, end: f64, y: &[f64; 7], x: &[f64]) -> Result<(), Error> {
        let first = (self.see)(0.0, y, None)?;
        // the motion comes first, and has a state without these numbers
        self.common.complete(first.clone())?;
        let first = self.common.whole(first, [x, &[]])?;
        self.common.integrated.iter().try_for_each(|e| e.begin(&first, self.start.shifted(end)))
    }

    fn slope(&mut self, t: f64, y: &[f64; 7], motion: &mut [f64; 7], x: &[f64], out: &mut [f64]) -> Result<(), Error> {
        let mut state = self.common.whole((self.see)(t, y, Some(motion))?, [x, &[]])?;
        let mut left: VecDeque<_> = places(&self.common.integrated).collect();
        let mut waited = 0;
        while let Some((e, place)) = left.pop_front() {
            if e.waits(&state) {
                left.push_back((e, place));
                waited += 1;
                if waited >= left.len() { break; }
                continue;
            }
            let Rates { own, motion: more } = e.rates(&state)?;
            let count = place.len();
            if own.len() < count || more.len() > 7 { return Err(Error::Numbers(e.name().into())); }
            out[place].copy_from_slice(&own[..count]);
            state.rates.put(e.name(), own);
            for (rate, more) in motion.iter_mut().zip(more) { *rate += more; }
            waited = 0;
        }
        Ok(())
    }

    fn adopt(&self, new: &State) -> Result<Vec<f64>, Error> { numbers(&self.common.integrated, new) }
}
