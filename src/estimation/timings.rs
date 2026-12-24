//! Dates and durations of burns that are to be found. A change of one moves others, and Orekit adds each change to them, so that
//! their last bits depend on all values that were tried.
use super::Guess;
use crate::events::{Driven, Limit};
use crate::propagation::{Burner, Forces, Parameter};

/// The burns of which something is to be found.
#[derive(Clone, Default)]
pub(super) struct Timings(Vec<(Burner, Driven)>);

impl Timings {
    pub fn new(forces: &Forces, parameters: &[Parameter]) -> Self {
        let mut all = Self::default();
        for p in parameters {
            let Parameter::Timing(burner, limit) = *p else { continue };
            let Some([start, stop]) = burner.dates(forces) else { continue };
            let k = all.0.iter().position(|b| b.0 == burner).unwrap_or_else(|| { all.0.push((burner, Driven::new(start, stop))); all.0.len() - 1 });
            // the propagation refuses what cannot be combined
            all.0[k].1.select(limit, true);
        }
        all
    }

    /// Tries these values of the parameters, of which there may be more.
    pub fn set(&mut self, parameters: &[Parameter], values: &[f64]) {
        for (p, &value) in parameters.iter().zip(values) {
            let Parameter::Timing(burner, limit) = *p else { continue };
            if let Some((_, driven)) = self.0.iter_mut().find(|b| b.0 == burner) { driven.set(limit, value); }
        }
    }

    pub fn iter(&self) -> impl Iterator<Item = &(Burner, Driven)> { self.0.iter() }
}

/// The first guess, as by `ParameterDrivenDateIntervalDetector`: how far a date is from the first one, or the duration.
pub(super) fn guess(forces: &Forces, burner: Burner, limit: Limit) -> Option<Guess> {
    let [start, stop] = burner.dates(forces)?;
    Some(if limit == Limit::Duration { Guess { limits: [0.0, f64::INFINITY], ..Guess::new(stop.since(start), 1.0) } } else { Guess::new(0.0, 1.0) })
}
