//! Propagators with derivatives that know the state at any date from a formula or from what is stored: the counterpart of `FieldAbstractAnalyticalPropagator`.
use super::common::{Common, Provided};
use super::events::{Along, Watch};
use super::steps::{Step, StepHandler};
use super::{Error, FieldLaw, FieldPath, FieldState, Orekit, Whereabouts};
use crate::coordinates::{StampedPlace, Triple};
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::propagation::events::{walk, At, EventState, Track};
use crate::propagation::Action;
use crate::time::{Dated, FieldEpoch};
use std::rc::Rc;
use std::sync::Arc;

/// Such a state has another date than asked, or events change it again and again.
fn endless() -> Error { Error::endless("the propagation does not reach its target") }

/// How a satellite moves, for [`Analytical`].
pub trait Formula<T: Scalar>: Clone {
    /// Whether each mass is that of the initial state with all that is computed for it at that moment.
    const MASS_OF_FIRST: bool = false;
    /// Whether the former initial state is asked for before a new one is taken, which fails where something for it cannot be computed.
    const ASKS_FORMER: bool = false;
    /// The frame of its states, if that is another one than that of the initial state.
    fn frame(&self) -> Option<Frame> { None }
    /// The names of data that the formula gives itself.
    fn names(&self) -> &[Arc<str>] { &[] }
    /// The first state, if that is worked out each time it is asked for, with the law of that moment and without what is computed for other states.
    fn first(&self, _tree: &FieldTree<'_, T>, _law: &dyn FieldLaw<T>) -> Option<Result<FieldState<T>, Error>> { None }
    /// The date whose state is always the initial one, with all that is computed for it, if there is such a date.
    fn origin(&self) -> Option<FieldEpoch<T>> { None }
    /// Puts more into a state after all that is computed for it.
    fn finish(&self, state: FieldState<T>) -> Result<FieldState<T>, Error> { Ok(state) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error>;
    fn mass(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error>;
    /// Whether the path can be asked for by a propagator between two dates: what is stored works out its own attitude too, and fails where that does.
    fn answers(&self, _tree: &FieldTree<'_, T>, _law: &dyn FieldLaw<T>, _at: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }

    /// The whole state at a date, without what is computed for it.
    fn state(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        let path = self.path(tree, at)?;
        let attitude = law.attitude(tree, &Moving(self), at, path.frame())?;
        FieldState::new(tree.plain(), path, attitude, self.mass(tree, at)?)
    }

    /// Starts anew from a state, and gives the one that it starts from then.
    fn reset(&mut self, _tree: &FieldTree<'_, T>, _law: &dyn FieldLaw<T>, _state: &FieldState<T>) -> Result<FieldState<T>, Error> { Err(Orekit::NonResetableState.into()) }
    /// Whether the propagator has the new initial state already when the formula refuses it.
    fn takes_at_once(&self) -> bool { false }
    /// Changes the motion from the date of a state on, or before it, up to the next change, and gives the new initial state if that is another one then.
    fn reset_from(&mut self, _tree: &FieldTree<'_, T>, _law: &dyn FieldLaw<T>, _state: &FieldState<T>, _forward: bool) -> Result<Option<FieldState<T>>, Error> { Err(Orekit::NonResetableState.into()) }
}

/// Where a formula says that the satellite is, for its attitude law.
struct Moving<'f, F>(&'f F);

impl<T: Scalar, F: Formula<T>> Whereabouts<T> for Moving<'_, F> {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> { self.0.path(tree, at)?.stamped_in(tree, frame) }
}

/// The motion between two dates as another propagator knows it: only path and mass, with which the attitude is found anew.
#[derive(Clone, Debug)]
pub struct Between<F>(F);

impl<T: Scalar, F: Formula<T>> Formula<T> for Between<F> {
    const MASS_OF_FIRST: bool = F::MASS_OF_FIRST;
    const ASKS_FORMER: bool = F::ASKS_FORMER;
    fn frame(&self) -> Option<Frame> { self.0.frame() }
    fn first(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>) -> Option<Result<FieldState<T>, Error>> { self.0.first(tree, law) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> { self.0.path(tree, at) }
    fn mass(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<T, Error> { self.0.mass(tree, at) }
    fn answers(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, at: &FieldEpoch<T>) -> Result<(), Error> { self.0.answers(tree, law, at) }
    fn takes_at_once(&self) -> bool { self.0.takes_at_once() }
    fn reset(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> { self.0.reset(tree, law, state) }
    fn reset_from(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>, forward: bool) -> Result<Option<FieldState<T>>, Error> { self.0.reset_from(tree, law, state, forward) }
}

/// A propagator by formula. `'l` is how long its law and what it computes live.
pub struct Analytical<'t, 'l, T: Scalar, F> {
    tree: &'t FieldTree<'t, T>,
    pub(super) common: Common<'l, T>,
    formula: F,
    /// From where to where the last propagation went.
    last: [FieldEpoch<T>; 2],
    /// What the propagator keeps that this one is only a part of. Its initial state counts.
    original: Option<Box<Common<'l, T>>>,
}

impl<'t, 'l, T: Scalar, F: Formula<T>> Analytical<'t, 'l, T, F> {
    pub(super) fn with(tree: &'t FieldTree<'t, T>, formula: F, law: Arc<dyn FieldLaw<T> + 'l>, initial: FieldState<T>) -> Self {
        Self { tree, common: Common::new(law, initial), formula, last: [FieldEpoch::PAST_INFINITY, FieldEpoch::FUTURE_INFINITY], original: None }
    }

    pub fn tree(&self) -> &'t FieldTree<'t, T> { self.tree }
    pub fn formula(&self) -> &F { &self.formula }
    /// The frame of its states.
    pub fn frame(&self) -> Frame { self.formula.frame().unwrap_or_else(|| self.original.as_deref().unwrap_or(&self.common).initial.frame()) }
    /// Another attitude law for what follows. The initial state stays as it is.
    pub fn set_law(&mut self, law: impl FieldLaw<T> + 'l) { self.common.law = Arc::new(law); }

    /// The initial state with all that is computed for it.
    pub fn initial(&self) -> Result<FieldState<T>, Error> {
        if let Some(at) = self.formula.origin() { return self.state(&at); }
        let common = self.original.as_deref().unwrap_or(&self.common);
        self.formula.first(self.tree, &*common.law).unwrap_or_else(|| common.first())
    }

    /// The law for a new start: a part hands that on to its original, which goes by its own law, whatever that of the part is by now.
    fn first_law(&self) -> Arc<dyn FieldLaw<T> + 'l> { Arc::clone(&self.original.as_deref().unwrap_or(&self.common).law) }

    /// Starts anew from another state.
    pub fn reset(&mut self, state: &FieldState<T>) -> Result<(), Error> {
        if self.original.is_some() { self.common.set(state.clone()); }
        if F::ASKS_FORMER { self.initial()?; }
        if self.formula.takes_at_once() { self.original.as_deref_mut().unwrap_or(&mut self.common).set(state.clone()); }
        let new = self.formula.reset(self.tree, &*self.first_law(), state)?;
        self.original.as_deref_mut().unwrap_or(&mut self.common).set(new);
        Ok(())
    }

    /// Changes the motion from the date of a state on, or before it, up to the next change, as an event does. The initial state and the start stay, but not for navigation satellites.
    pub fn reset_from(&mut self, state: &FieldState<T>, forward: bool) -> Result<(), Error> {
        let new = self.formula.reset_from(self.tree, &*self.first_law(), state, forward)?;
        let common = self.original.as_deref_mut().unwrap_or(&mut self.common);
        match new { Some(new) => common.set(new), None => common.changed(state) }
        Ok(())
    }

    /// Where the next propagation starts if nothing else is said: the end of the last one.
    pub fn start(&self) -> FieldEpoch<T> { self.common.start }
    pub fn provided(&self) -> &[Provided<'l, T>] { &self.common.provided }
    /// Computes something more for each state from now on, under a name that is not used yet.
    pub fn provide(&mut self, new: Provided<'l, T>) -> Result<(), Error> { self.common.provide(new, self.formula.names()) }
    /// Computes what has this name no longer.
    pub fn withdraw(&mut self, name: &str) { self.common.withdraw(name); }

    /// The state at a date with all its data, without going there.
    pub fn state(&self, at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        if let Some(original) = &self.original { self.formula.answers(self.tree, &*original.law, at)?; }
        let mut state = self.formula.state(self.tree, &*self.common.law, at)?;
        if F::MASS_OF_FIRST { state.mass = self.initial()?.mass; }
        self.formula.finish(self.common.complete(state)?)
    }

    /// Goes on to a date.
    pub fn propagate(&mut self, target: &FieldEpoch<T>) -> Result<FieldState<T>, Error> { self.go(target, Along::default()) }
    /// Goes on to a date with company.
    pub fn go(&mut self, target: &FieldEpoch<T>, along: Along<'_, T>) -> Result<FieldState<T>, Error> { self.run(self.common.start, target, along) }

    /// Goes from one date to another, forward or backward, with company, and gives the state at the end.
    pub fn run(&mut self, start: FieldEpoch<T>, target: &FieldEpoch<T>, along: Along<'_, T>) -> Result<FieldState<T>, Error> {
        self.last[0] = start;
        self.common.begin(self.formula.names(), target)?;
        let forward = !target.is_before(&start);
        let Along { mut steps, events } = along;
        let mut from = Rc::new(self.state(&start)?);
        let law = self.common.law.clone();
        let own = law.switches();
        let mut watch = (events.is_some() || !own.is_empty()).then(|| Watch::with((!own.is_empty()).then_some((&*law, own.as_slice())), events, forward));
        if let Some(watch) = &mut watch { watch.begin(&from, target)?; }
        if let Some(steps) = &mut steps { steps.begin(&from, target)?; }
        let mut states: Vec<_> = watch.iter().flat_map(Watch::events).map(|(event, threshold)| EventState::with(event, threshold, forward, from.at())).collect();
        let mut begun = false;
        for _ in 0..MOST_CHANGES {
            let to = Rc::new(self.state(target)?);
            let ends = [&from, &to].map(|end| (end.at(), Here(Some(end.clone()))));
            let mut course = Course { by: self, watch: watch.as_mut(), steps: steps.as_deref_mut(), forward, from, to: to.at(), new: None, failed: None };
            let gone = if begun { Ok(()) } else { states.iter_mut().enumerate().try_for_each(|(i, s)| s.begin(i, &ends[0], &mut course)) };
            begun = true;
            let gone = gone.and_then(|()| walk(&mut states, ends[0].clone(), ends[1].clone(), &mut course, &mut Vec::new()));
            let Course { from: last, new, failed, .. } = course;
            // as in Orekit, what fails while a root is looked for is a root that is not found
            if let Err(lost) = &gone && lost.is_root() { return Err(lost.error()); }
            if let Some(why) = failed { return Err(why); }
            let mut show = |ends: [&FieldState<T>; 2]| match &mut steps { Some(steps) => steps.step(&Leg { by: self, ends, forward }), None => Ok(()) };
            let end = match gone.map_err(|lost| lost.error())? {
                None => {
                    show([&last, &to])?;
                    // the date of the state can have other derivatives than the target: Orekit then tries for ever to reach that
                    if to.at() != *target { return Err(endless()); }
                    to
                }
                Some((Action::Stop, (_, Here(Some(end))))) => { show([&last, &end])?; end }
                Some(_) => {
                    let new = new.unwrap_or(last);
                    self.reset_from(&new, forward)?;
                    if let Some(watch) = &mut watch { watch.restart(!target.is_before(&new.at())); }
                    from = Rc::new(self.state(&new.at())?);
                    continue;
                }
            };
            if let Some(steps) = steps { steps.finish(&end)?; }
            let end = self.state(&end.at())?;
            if let Some(watch) = &mut watch { watch.finish(&end)?; }
            self.last[1] = end.at();
            self.common.start = end.at();
            return Ok(end);
        }
        Err(endless())
    }

    /// The motion between the ends of the last propagation, to be asked later. It has a copy of all it needs, while Orekit's stays tied to the propagator.
    pub fn ephemeris(&self) -> Result<Analytical<'t, 'l, T, Between<F>>, Error> {
        let mut part = Analytical::with(self.tree, Between(self.formula.clone()), self.common.law.clone(), self.initial()?);
        part.common.provided = self.common.provided.clone();
        part.original = Some(Box::new(self.original.as_deref().unwrap_or(&self.common).clone()));
        let [a, b] = self.last;
        part.last = if b.is_before(&a) { [b, a] } else { [a, b] };
        Ok(part)
    }

    /// Place at a date in a frame, to which it goes.
    pub fn place(&mut self, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> { self.propagate(at)?.path.stamped_in(self.tree, frame) }
    /// The position alone, which can have other last digits.
    pub fn position(&mut self, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { self.propagate(at)?.path.position_in(self.tree, frame) }
}

impl<T: Scalar, F: Formula<T>> Analytical<'_, '_, T, Between<F>> {
    /// The earlier and the later end of the propagation; infinitely far away if there was none.
    pub fn span(&self) -> [FieldEpoch<T>; 2] { self.last }
}

/// How often the state may change in one propagation. Orekit has no limit and never ends if an event comes back at once each time.
const MOST_CHANGES: usize = 100_000;

/// A state on the way. There is none after a failure.
struct Here<T: Scalar>(Option<Rc<FieldState<T>>>);

impl<T: Scalar> Clone for Here<T> { fn clone(&self) -> Self { Self(self.0.clone()) } }

/// The way between two changes of the state, on which detectors look for events.
struct Course<'x, 't, 'l, 'c, 'h, T: Scalar, F> { by: &'x Analytical<'t, 'l, T, F>, watch: Option<&'x mut Watch<'c, T>>, steps: Option<&'x mut (dyn StepHandler<T> + 'h)>, forward: bool,
    /// Up to where the handler of steps has seen all.
    from: Rc<FieldState<T>>,
    /// Where the way ends, which is behind after an event whose new state lies after the target.
    to: FieldEpoch<T>,
    /// The state after the latest event, if it is another one.
    new: Option<Rc<FieldState<T>>>,
    failed: Option<Error> }

impl<T: Scalar, F> Course<'_, '_, '_, '_, '_, T, F> {
    /// Does something with a state. The first failure ends the search.
    fn with<R>(&mut self, state: Option<&FieldState<T>>, act: impl FnOnce(&mut Watch<T>, &FieldState<T>, &FieldTree<'_, T>) -> Result<R, Error>) -> Option<R> {
        if self.failed.is_some() { return None; }
        act(self.watch.as_deref_mut()?, state?, self.by.tree).map_err(|why| self.failed = Some(why)).ok()
    }
}

impl<T: Scalar, F: Formula<T>> Course<'_, '_, '_, '_, '_, T, F> {
    /// Shows the handler of steps the way up to a state.
    fn show(&mut self, state: &FieldState<T>) -> Result<(), Error> {
        match &mut self.steps { Some(steps) => steps.step(&Leg { by: self.by, ends: [&self.from, state], forward: self.forward }), None => Ok(()) }
    }
}

impl<T: Scalar, F: Formula<T>> Track for Course<'_, '_, '_, '_, '_, T, F> {
    type Time = FieldEpoch<T>;
    type State = Here<T>;
    /// The date is that of the state.
    fn at(&mut self, asked: FieldEpoch<T>) -> At<FieldEpoch<T>, Here<T>> {
        if self.failed.is_none() {
            match self.by.state(&asked) { Ok(state) => return (state.at(), Here(Some(Rc::new(state)))), Err(why) => self.failed = Some(why) }
        }
        (asked, Here(None))
    }
    fn switch(&mut self, event: usize, at: &At<FieldEpoch<T>, Here<T>>) -> f64 { self.with(at.1.0.as_deref(), |watch, state, tree| watch.value(tree, event, state)).map_or(f64::NAN, T::value) }
    fn max_check(&mut self, event: usize, at: &At<FieldEpoch<T>, Here<T>>) -> Option<f64> {
        // without a state nothing is left to look for
        let forward = self.to.since(&at.0).value() >= 0.0;
        Some(self.with(at.1.0.as_deref(), |watch, state, tree| watch.interval(tree, event, state, forward)).unwrap_or(f64::INFINITY))
    }
    fn is_lost(&self) -> bool { self.failed.is_some() }
    fn looks_back(&self) -> bool { true }
    /// The state has another date than the event that Orekit was looking for, which it finds out only after the handler of steps.
    fn give_up(&mut self, (_, here): &At<FieldEpoch<T>, Here<T>>) { if let (None, Some(state)) = (&self.failed, &here.0) { self.failed = self.show(state).err(); } }
    /// The handler of steps sees the way up to an event before that is told.
    fn respond(&mut self, event: usize, (_, here): &At<FieldEpoch<T>, Here<T>>, increasing: bool, _: Action) -> Action {
        // another detector may have failed right here
        let (None, Some(state)) = (&self.failed, here.0.clone()) else { return Action::Stop };
        self.failed = self.show(&state).err();
        if self.failed.is_some() { return Action::Stop; }
        self.from = state.clone();
        match self.with(Some(&state), |watch, state, tree| watch.occurred(tree, event, state, increasing)) { Some((action, new)) => { self.new = new.map(Rc::new); action } None => Action::Stop }
    }
}

/// The way of one propagation from the last event, or from its start, to its end.
struct Leg<'x, 't, 'l, T: Scalar, F> { by: &'x Analytical<'t, 'l, T, F>, ends: [&'x FieldState<T>; 2], forward: bool }

impl<T: Scalar, F: Formula<T>> Step<T> for Leg<'_, '_, '_, T, F> {
    fn previous(&self) -> Result<&FieldState<T>, Error> { Ok(self.ends[0]) }
    fn current(&self) -> Result<&FieldState<T>, Error> { Ok(self.ends[1]) }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: &FieldEpoch<T>) -> Result<FieldState<T>, Error> { self.by.state(date) }
}
