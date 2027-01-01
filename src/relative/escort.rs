//! A chaser that is carried along a propagation of its target, with impulses that events of this propagation set off: Orekit's `RelativeProvider` as additional data and its `RelativeManeuver`.
use super::{Chaser, Target};
use crate::control::Aim;
use crate::errors::Error;
use crate::events::{Effect, Flown, Watch};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::{Maneuvers, Outcome, Variables};
use crate::time::Epoch;

#[cold]
fn unknown() -> Error { Error::refused("an impulse for a chaser that is not there") }

/// How a chaser moves from impulse to impulse.
#[derive(Clone, Debug)]
pub struct Escort { forward: bool, first: Chaser, later: Vec<Chaser> }

impl Escort {
    /// Without impulses yet. `forward` tells in which direction of time the target is propagated.
    pub fn new(chaser: Chaser, forward: bool) -> Self { Self { forward, first: chaser, later: Vec::new() } }

    /// Changes the velocity where the target is now; a propagation backwards undoes the impulse. An error where [`Chaser::after_impulse`] fails.
    pub fn push(&mut self, target: &Target, delta_v: Vector3) -> Result<(), Error> {
        let sign = if self.forward { 1.0 } else { -1.0 };
        let next = self.last().after_impulse(target, delta_v.scale(sign))?;
        self.later.push(next);
        Ok(())
    }

    /// The motion after the last impulse, which is what Orekit's provider keeps.
    pub fn last(&self) -> &Chaser { self.later.last().unwrap_or(&self.first) }

    /// The motion that holds at a date; at that of an impulse it is the one after it.
    pub fn on(&self, date: Epoch) -> &Chaser {
        let begun = |c: &&Chaser| if self.forward { c.start.date <= date } else { c.start.date >= date };
        self.later.iter().rev().find(begun).unwrap_or(&self.first)
    }

    /// Carries chasers along a numerical propagation from `start`, by its impulses with [`Aim::Chaser`]. An error if one of them fails, or the target has no orbit there.
    pub fn numerical(chasers: &[Chaser], maneuvers: &Maneuvers, outcome: &Outcome<7>, variables: Variables, mu: f64, start: Epoch, forward: bool) -> Result<Vec<Self>, Error> {
        let mut all: Vec<_> = chasers.iter().map(|&c| Self::new(c, forward)).collect();
        for (event, y) in &outcome.changes {
            let Some(Aim::Chaser { chaser, delta_v }) = maneuvers.set_off(event.event).map(|i| i.aim) else { continue };
            let date = start.shifted(event.t);
            let orbit = Orbit::accept(variables, [y[0], y[1], y[2], y[3], y[4], y[5]], [0.0; 6], mu);
            all.get_mut(chaser).ok_or_else(unknown)?.push(&Target::of(&orbit, date)?, delta_v)?;
        }
        Ok(all)
    }

    /// The same along the flight of a target on an analytical model, by its effects with [`Aim::Chaser`].
    pub fn analytical(chasers: &[Chaser], watches: &[Watch], flown: &Flown, forward: bool) -> Result<Vec<Self>, Error> {
        let mut all: Vec<_> = chasers.iter().map(|&c| Self::new(c, forward)).collect();
        for (k, state) in &flown.changes {
            let Some(Effect::Impulse { aim: Aim::Chaser { chaser, delta_v }, .. }) = watches[*k].effect else { continue };
            all.get_mut(chaser).ok_or_else(unknown)?.push(&Target::of(&state.orbit, state.date)?, delta_v)?;
        }
        Ok(all)
    }
}
