//! Mean elements on their way with a handler of steps, as Orekit shows them (`DSSTPropagator`).
use crate::errors::Error;
use crate::orbits::{argument::solvable, not_closed, smooth::{no_argument, Origin}};
use super::course::Course;
use super::osculating::{converted, high_enough, Slots, Terms, SEARCH};
use super::{Auxiliary, Averaged, Forces, Motion, Orbit, Partials, State};
use crate::propagation::{observed::{carry, Freight, Landed, Pace, Turned}, Parameter, Recording, Scheme};
use crate::propagator::{self, StepHandler, Watch};
use crate::time::Epoch;
use std::cell::RefCell;
use std::rc::Rc;

/// One propagation. What the equations have decided about bodies, sunlight and drag stays in `averaged` for the next one, as in Orekit.
pub(crate) struct Way<'x, 'a> { pub forces: Forces<'a>, pub averaged: &'x mut Option<Averaged<'a>>, pub from: Epoch, pub target: Epoch, pub steps: &'x Scheme<7>,
    /// Whether the orbit at the start is osculating, and whether the states on the way are.
    pub osculating: [bool; 2],
    pub keep: bool,
    /// Those of matrices beside the elements, if there are any.
    pub parameters: Option<&'x [Parameter]> }

/// Makes a state of a date and elements of the wanted kind, the rates of the mean ones, and what is integrated beside them with its rates.
pub(crate) type Seen<'x> = dyn Fn(Epoch, &State, &State, Turned, [&[f64]; 2]) -> Result<propagator::State, Error> + 'x;

/// What is left of it: the time, the state at the end, all steps with their short-period terms if they are wanted, and what was integrated beside the elements.
pub(crate) type Gone<'a> = (f64, propagator::State, Option<(Recording<7>, Option<Slots<'a>>)>, Landed);

/// The equations, which are made for the first state.
pub(crate) fn made<'p, 'a>(place: &'p mut Option<Averaged<'a>>, forces: Forces<'a>, date: Epoch, first: &Orbit, mass: f64) -> &'p mut Averaged<'a> {
    place.get_or_insert_with(|| Averaged::with(forces, date, &first.state(mass)))
}

/// An osculating orbit as a mean one, in the same variables.
pub(crate) fn averaged(equations: &mut Averaged, date: Epoch, given: &crate::orbits::Orbit, mass: f64) -> Result<crate::orbits::Orbit, Error> {
    high_enough(given)?;
    converted(equations, date, Orbit::of(given)?, mass, SEARCH)?.through(given.variables, given.mu)
}

pub(crate) fn travel<'a>(way: Way<'_, 'a>, orbit: &crate::orbits::Orbit, mass: f64, freight: Option<Freight>, see: &Seen, handler: Option<&mut (dyn StepHandler + '_)>, watch: Option<&mut Watch>) -> Result<Gone<'a>, Error> {
    let Way { forces, averaged: place, from, target, steps, osculating: [given, short], keep, parameters } = way;
    let end = target.since(from);
    let mut mean = Orbit::of(orbit)?;
    let averaged = made(place, forces, from, &mean, mass);
    let mut own = *orbit;
    if given {
        own = self::averaged(averaged, from, orbit, mass)?;
        mean = Orbit::of(&own)?;
    }
    let y = mean.state(mass);
    // Orekit makes the first terms from the orbit in its own variables
    let x = Auxiliary::seen_in(&own, &y)?;
    averaged.restart_from(from, x, short)?;
    let terms = short.then(|| {
        let first = averaged.short_periods_of(&[(from, mean, mass)], |_| x);
        let all = (keep || watch.is_some()).then(|| Slots::new(first.clone(), end >= 0.0));
        let mut terms = Terms::new(first, from, end >= 0.0);
        terms.all = all;
        Rc::new(RefCell::new(terms))
    });
    let of_kind = |date: Epoch, y: &State| terms.as_ref().map_or(*y, |t| t.borrow().add_to(date, y));
    let mut motion = Motion { averaged: place.take().expect("it was made above"), start: from, short: terms.clone(), parameters: &[], seen: super::Points::NONE, why: None };
    let done = {
        let mut course = Course::<7>::new(&mut motion, None, None, end);
        course.recording = keep.then(Recording::default);
        course.flow = parameters.map(|p| (p, Partials::nothing(p.len(), 0.0)));
        let show = |t: f64, y: &State, slope: &State, turned: Turned, beside: [&[f64]; 2]| {
            let date = from.shifted(t);
            // there must be a mean orbit too, also where a search goes far beyond a short step
            // nor can the terms be added where Kepler's equation has no solution
            let (open, mean) = (short && y[1] * y[1] + y[2] * y[2] >= 1.0, y);
            let y = if open { [f64::NAN; 7] } else { of_kind(date, y) };
            let y = if y[5].is_nan() { [f64::NAN; 7] } else { y };
            see(date, &y, slope, turned, beside).map_err(|why| if open { not_closed("EquinoctialOrbit") }
                else if short && y[0].is_nan() && !mean[5].is_nan() && !solvable(mean[1], mean[2], mean[5]) { no_argument(Origin::Longitude) } else { why })
        };
        carry(course, freight, &show, handler, watch, from, &y, end, Pace::By(steps), keep).and_then(|(done, mut course, landed)| {
            let recording = course.recording.take();
            Ok((course.finish(done)?, recording, landed))
        })
    };
    *place = Some(motion.averaged);
    let (done, recording, landed) = done?;
    let date = if done.t == end { target } else { from.shifted(done.t) };
    let last = see(date, &of_kind(date, &done.y), &done.slope, Turned::Whole, landed.x())?;
    Ok((done.t, last, recording.map(|r| (r, terms.and_then(|t| t.borrow_mut().collected()))), landed))
}
