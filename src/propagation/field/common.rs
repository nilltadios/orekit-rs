//! What all propagators with derivatives keep, as `FieldAbstractPropagator` does, and what they compute for each state beside the motion.
use super::{Error, Extra, FieldLaw, FieldState, Orekit};
use crate::math::scalar::Scalar;
use crate::time::{Dated, FieldEpoch, FieldSpans};
use std::sync::Arc;

/// Numbers, or another thing, that a propagator computes under a name for each of its states (`FieldAdditionalDataProvider`).
pub trait Provider<T: Scalar> {
    fn name(&self) -> &str;
    /// Before each propagation, with the initial state as it was given.
    fn begin(&self, _initial: &FieldState<T>, _target: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }
    /// Whether something that this needs is still missing in the state. The others get their turn then, and this one is asked again; if all that are left wait, the state stays without their data.
    fn waits(&self, _state: &FieldState<T>) -> bool { false }
    fn data(&self, state: &FieldState<T>) -> Result<Extra<T>, Error>;
}

/// Another state in place of one.
pub type Change<'l, T> = Arc<dyn Fn(FieldState<T>) -> Result<FieldState<T>, Error> + 'l>;

/// Something that goes into every state.
pub enum Provided<'l, T> {
    Data(Arc<dyn Provider<T> + 'l>),
    /// A change of the state itself (`FieldAbstractStateModifier`). Its name is empty, so that a propagator can have only one, as in Orekit.
    Change(Change<'l, T>),
}

impl<T> Clone for Provided<'_, T> { fn clone(&self) -> Self { match self { Self::Data(p) => Self::Data(p.clone()), Self::Change(c) => Self::Change(c.clone()) } } }

impl<'l, T: Scalar> Provided<'l, T> {
    pub fn data(provider: impl Provider<T> + 'l) -> Self { Self::Data(Arc::new(provider)) }
    pub fn name(&self) -> &str { match self { Self::Data(p) => p.name(), Self::Change(_) => "" } }
}

pub(super) struct Common<'l, T> {
    pub law: Arc<dyn FieldLaw<T> + 'l>,
    pub initial: FieldState<T>,
    /// Where the next propagation starts.
    pub start: FieldEpoch<T>,
    /// Data that came with the initial state and that nothing computes: they stay as they are until an event changes them. As in Orekit they are taken at the start of a propagation, so that a
    /// new initial state shows its own only after the next one.
    kept: Vec<(Arc<str>, FieldSpans<Extra<T>, T>)>,
    pub provided: Vec<Provided<'l, T>>,
}

impl<T: Scalar> Clone for Common<'_, T> {
    fn clone(&self) -> Self { Self { law: self.law.clone(), initial: self.initial.clone(), start: self.start, kept: self.kept.clone(), provided: self.provided.clone() } }
}

impl<'l, T: Scalar> Common<'l, T> {
    pub fn new(law: Arc<dyn FieldLaw<T> + 'l>, initial: FieldState<T>) -> Self { Self { law, start: initial.at(), initial, kept: Vec::new(), provided: Vec::new() } }

    pub fn set(&mut self, state: FieldState<T>) { self.start = state.at(); self.initial = state; }

    /// The initial state with all that is computed.
    pub fn first(&self) -> Result<FieldState<T>, Error> { self.complete(self.initial.clone()) }

    pub fn provide(&mut self, new: Provided<'l, T>, taken: &[Arc<str>]) -> Result<(), Error> {
        if self.is_computed(new.name()) || taken.iter().any(|name| &**name == new.name()) { return Err(Error::new(Orekit::AdditionalStateNameAlreadyInUse, [new.name().into()])); }
        self.provided.push(new);
        Ok(())
    }
    pub fn withdraw(&mut self, name: &str) { self.provided.retain(|p| p.name() != name); }
    pub fn is_computed(&self, name: &str) -> bool { self.provided.iter().any(|p| p.name() == name) }

    /// Before a propagation. The model itself computes what has the names `taken`.
    pub fn begin(&mut self, taken: &[Arc<str>], target: &FieldEpoch<T>) -> Result<(), Error> { self.keep(taken); self.prepare(target) }
    /// Takes the data that nothing computes from the initial state.
    pub fn keep(&mut self, taken: &[Arc<str>]) {
        self.kept = self.initial.extra.iter().filter(|(name, _)| !self.is_computed(name) && !taken.contains(name)).map(|(name, thing)| (name.clone(), FieldSpans::always(thing.clone()))).collect();
    }
    /// Tells all that computes data where the propagation is to end.
    pub fn prepare(&self, target: &FieldEpoch<T>) -> Result<(), Error> {
        self.provided.iter().try_for_each(|p| match p { Provided::Data(p) => p.begin(&self.initial, target), Provided::Change(_) => Ok(()) })
    }

    /// Puts everything into a state, in the order of the list as far as nothing has to wait.
    pub fn complete(&self, mut state: FieldState<T>) -> Result<FieldState<T>, Error> {
        let at = state.at();
        for (name, spans) in &self.kept { state.extra.put(name.clone(), spans.at(&at).clone()); }
        let mut left: Vec<&Provided<T>> = self.provided.iter().collect();
        // one round after the other, while each round finds something to do
        while !left.is_empty() {
            let mut waiting = Vec::new();
            for one in &left {
                match one {
                    Provided::Data(p) if p.waits(&state) => waiting.push(*one),
                    Provided::Data(p) => { let new = p.data(&state)?; state.extra.put(p.name(), new); }
                    Provided::Change(change) => state = change(state)?,
                }
            }
            if waiting.len() == left.len() { break; }
            left = waiting;
        }
        Ok(state)
    }

    /// An event has led to another state, whose data hold from there on, or before it. Which of both it is follows from the start of the next propagation, as in Orekit.
    pub fn changed(&mut self, state: &FieldState<T>) {
        let at = state.at();
        let forward = at.since(&self.start).value() >= 0.0;
        for (name, thing) in state.extra.iter() {
            let Some((_, spans)) = self.kept.iter_mut().find(|k| k.0 == *name) else { continue };
            if forward { spans.change_after(at, thing.clone(), false); } else { spans.change_before(at, thing.clone(), false); }
        }
    }
}
