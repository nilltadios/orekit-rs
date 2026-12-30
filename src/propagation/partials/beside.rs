//! A motion that also tells how its rates change with what is integrated and with parameters, for matrices that go along as numbers beside it (`StateTransitionMatrixGenerator`).
use super::{Parameter, Partials};
use crate::math::Vector3;
use crate::propagation::observed::{Flow, Host, Jump};
use crate::propagation::{Action, Event, Forces, Free, Motion, Occurrence, Problem, State, Step};
use crate::propagator;

pub(crate) struct Varied<'a, 'w> { pub motion: Motion<'a, 'w>, pub(in crate::propagation) partials: Partials<'a> }

impl<'a, 'w> Varied<'a, 'w> {
    pub fn new(motion: Motion<'a, 'w>, parameters: &'a [Parameter]) -> Self { Self { partials: Partials::new(parameters, motion.free.is_some()), motion } }

    /// Whether Orekit's derivatives of these forces are known, and all of these parameters have one.
    pub fn knows(forces: &Forces, free: Option<&Free>, parameters: &[Parameter]) -> bool {
        parameters.len() <= 16 && !parameters.iter().any(|p| matches!(p, Parameter::Epoch | Parameter::Mass))
            && match free { Some(free) => free.differentiable(false), None => forces.differentiable() }
    }
}

impl Problem<7> for Varied<'_, '_> {
    fn slope(&mut self, t: f64, y: &State) -> State {
        self.partials.reset();
        let slope = self.motion.slope_along(t, y, &mut self.partials);
        self.motion.left_range |= self.partials.inside || self.motion.free.is_some_and(|free| free.undifferentiable(Vector3::new(y[0], y[1], y[2]), false));
        slope
    }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &State) -> f64 { self.motion.switch(event, t, y) }
    fn sign(&mut self, event: usize, t: f64, y: &State) -> Option<f64> { self.motion.sign(event, t, y) }
    fn max_check(&mut self, event: usize, t: f64, y: &State) -> Option<f64> { self.motion.max_check(event, t, y) }
    fn show(&mut self, slope: impl FnOnce() -> State) { self.motion.show(slope); }
    fn respond(&mut self, event: &Occurrence, y: &State, action: Action) -> Action { self.motion.respond(event, y, action) }
    fn restart(&mut self, event: &Occurrence, y: &State) -> (f64, State) { self.motion.restart(event, y) }
    fn every_point(&self) -> bool { self.motion.every_point() }
    fn is_lost(&self) -> bool { self.motion.is_lost() }
    fn stepped(&mut self, step: &mut Step<7>) { self.motion.stepped(step); }
    fn accepted(&mut self, step: &mut Step<7>) { self.motion.accepted(step); }
}

impl Host<7> for Varied<'_, '_> {
    fn noted(&mut self, t: f64) { self.motion.noted(t); }
    fn adopt(&mut self, new: &propagator::State) -> Option<State> { self.motion.adopt(new) }
    fn resumed(&mut self, t: f64, y: &State) { self.motion.resumed(t, y); }
    /// Also where matrices jump at the edge of a shadow.
    fn renews(&self, event: usize) -> bool { event < self.motion.guided_from }
    fn goes_on(&self) -> bool { self.motion.goes_on() }
    fn looks_at_rates(&self, event: usize) -> bool { self.motion.looks_at_rates(event) }
    fn flow(&self) -> Option<Flow<'_>> { Some(Flow::Moving { factor: &self.partials.factor, columns: &self.partials.columns }) }
    /// At the edge of a shadow, after which Orekit goes on from the date.
    fn jump(&mut self, event: usize, t: f64, y: &State) -> Option<(f64, Option<Jump>)> {
        let (threshold, edge) = self.motion.crossed(event, t, y)?;
        let date = self.motion.start.shifted(t);
        Some((date.since(self.motion.start), self.motion.jump(threshold, edge, date, y).map(|([x, y, z, _], sooner)| Jump { acceleration: [x, y, z], sooner })))
    }
}
