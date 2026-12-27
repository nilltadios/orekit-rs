//! What is computed for each state beside the motion: the counterpart of `AdditionalDataProvider` and `AbstractStateModifier`.
use super::joined::Effect;
use super::{Error, Numbers, State};
use crate::time::Epoch;
use std::sync::Arc;

/// Numbers under a name that a propagator computes for each of its states.
pub trait Provider: Send + Sync {
    fn name(&self) -> &str;
    /// Before each propagation, with the initial state as it was given.
    fn begin(&self, _initial: &State, _target: Epoch) -> Result<(), Error> { Ok(()) }
    /// Whether something that this needs is still missing in the state. The others get their turn then, and this one is asked again; if all that are left wait, the state stays without their numbers.
    fn waits(&self, _state: &State) -> bool { false }
    fn numbers(&self, state: &State) -> Result<Vec<f64>, Error>;
}

/// Numbers from a function, once all that it needs is there.
pub struct Computed<F> { pub name: String, pub needs: Vec<String>, pub of: F }

impl<F: Fn(&State) -> Result<Vec<f64>, Error> + Send + Sync> Provider for Computed<F> {
    fn name(&self) -> &str { &self.name }
    fn waits(&self, state: &State) -> bool { self.needs.iter().any(|name| state.data.get(name).is_none()) }
    fn numbers(&self, state: &State) -> Result<Vec<f64>, Error> { (self.of)(state) }
}

/// Something that goes into every state.
#[derive(Clone)]
pub enum Provided<'a> {
    Numbers(Arc<dyn Provider + 'a>),
    /// A change of the state itself. Its name is empty, so that a propagator can have only one, as in Orekit.
    Change(Effect<'a>),
}

impl<'a> Provided<'a> {
    pub fn numbers(provider: impl Provider + 'a) -> Self { Self::Numbers(Arc::new(provider)) }
    pub fn name(&self) -> &str { match self { Self::Numbers(p) => p.name(), Self::Change(_) => "" } }
}

/// Puts everything into a state, in the order of the list as far as nothing has to wait.
pub(super) fn fill(all: &[Provided], mut state: State) -> Result<State, Error> {
    let mut left: Vec<&Provided> = all.iter().collect();
    // one round after the other, while each round finds something to do
    while !left.is_empty() {
        let mut waiting = Vec::new();
        for one in &left {
            match one {
                Provided::Numbers(p) if p.waits(&state) => waiting.push(*one),
                Provided::Numbers(p) => { let new = p.numbers(&state)?; state.data.put(p.name(), new); }
                Provided::Change(change) => state = change(state)?,
            }
        }
        if waiting.len() == left.len() { break; }
        left = waiting;
    }
    Ok(state)
}

impl Numbers {
    /// Those that nothing computes.
    pub(super) fn others<'x>(&'x self, all: &'x [Provided]) -> impl Iterator<Item = (&'x Arc<str>, &'x [f64])> { self.iter().filter(|(name, _)| !all.iter().any(|p| p.name() == &***name)) }
}
