//! States with derivatives that were found before, as `FieldEphemeris`.
use super::formula::{Analytical, Formula};
use super::laws::AlongFrame;
use super::{Error, FieldLaw, FieldPath, FieldState, Interpolator, Orekit};
use crate::errors::Hipparchus;
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::time::{Dated, FieldEpoch, Interpolation};
use std::sync::Arc;

/// A satellite between states that are known.
#[derive(Clone, Debug)]
pub struct Stored<T> {
    /// In the order of their dates.
    states: Arc<Vec<FieldState<T>>>,
    how: Interpolator,
    names: Arc<[Arc<str>]>,
    span: [FieldEpoch<T>; 2],
    frame: Frame,
}

/// Orekit asks for the first one.
fn no_states() -> Error { Error::unchecked("there are no states") }

impl<T: Scalar> Stored<T> {
    pub fn states(&self) -> &[FieldState<T>] { &self.states }
    /// The dates of the first and the last state, in the order in which they were given.
    pub fn span(&self) -> [FieldEpoch<T>; 2] { self.span }

    fn found(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        // unlike the interpolation itself this asks for a date inside even if all states are needed
        let near = Interpolation { points: self.how.points(), ..self.how.rules }.around(&self.states, at.date, |s| s.at().date)?;
        self.how.state(tree, near, at)
    }
}

impl<T: Scalar> Formula<T> for Stored<T> {
    fn frame(&self) -> Option<Frame> { Some(self.frame) }
    fn names(&self) -> &[Arc<str>] { &self.names }
    fn first(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>) -> Option<Result<FieldState<T>, Error>> { Some(self.state(tree, law, &self.span[0])) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> {
        match self.found(tree, at)?.path { path @ FieldPath::Orbit(..) => Ok(path), FieldPath::Free(_) => Err(Orekit::UndefinedOrbit.into()) }
    }
    fn mass(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.found(tree, at)?.mass) }
    fn answers(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, at: &FieldEpoch<T>) -> Result<(), Error> { self.state(tree, law, at).map(|_| ()) }
    /// The law gives the attitude, whatever that of the states is.
    fn state(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        let state = self.found(tree, at)?;
        let attitude = law.attitude(tree, &state.path, at, state.frame())?;
        state.with_attitude(tree.plain(), attitude)
    }
}

impl<'t, 'l, T: Scalar> Analytical<'t, 'l, T, Stored<T>> {
    /// A satellite that goes from one state to the next, with the axes of the frame of the first as attitude. It cannot be reset.
    pub fn stored(tree: &'t FieldTree<'t, T>, states: Vec<FieldState<T>>, how: Interpolator) -> Result<Self, Error> {
        let frame = states.first().ok_or_else(no_states)?.frame();
        Self::stored_with(tree, states, how, AlongFrame(frame))
    }

    pub fn stored_with(tree: &'t FieldTree<'t, T>, mut states: Vec<FieldState<T>>, how: Interpolator, law: impl FieldLaw<T> + 'l) -> Result<Self, Error> {
        let (Some(first), Some(last)) = (states.first(), states.last()) else { return Err(no_states()) };
        for state in &states {
            first.is_compatible(state)?;
            if first.orbit().is_some() != state.orbit().is_some() { return Err(Orekit::DifferentStateDefinition.into()); }
        }
        if how.most() > states.len() { return Err(Error::new(Orekit::NotEnoughData, [states.len().into()])); }
        if how.points() > states.len() { return Err(Error::new(Orekit::NotEnoughCachedNeighbors, [states.len().into(), how.points().into()])); }
        if how.points() == 0 { return Err(Error::new(Hipparchus::NumberTooSmall, [0.into(), 1.into()])); }
        let (span, frame, names) = ([first.at(), last.at()], first.frame(), first.extra.iter().map(|(name, _)| name.clone()).collect());
        states.sort_by(|a, b| a.at().compare(&b.at()));
        let (formula, law) = (Stored { states: Arc::new(states), how, names, span, frame }, Arc::new(law));
        let initial = formula.state(tree, &*law, &span[0])?;
        Ok(Self::with(tree, formula, law, initial))
    }
}
