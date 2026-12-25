//! Dates and durations of burns that are to be found. A change of one moves others, and Orekit adds each change to them, so that
//! their last bits depend on all values that were tried.
use super::several::Sought;
use super::Guess;
use crate::events::{Driven, Limit};
use crate::propagation::{Burner, Forces, Parameter};

/// The burns of all satellites of which something is to be found.
#[derive(Default)]
pub(super) struct Timings(Vec<Burn>);

struct Burn { satellite: usize, burner: Burner, driven: Driven,
    /// The first of those that are bound to each other.
    bound: usize }

impl Timings {
    /// If burns of several satellites have parameters of the same name, Orekit's fit binds also those that are not looked for, so that each of the satellites moves the burns of all (NEW-7 in
    /// docs/UPSTREAM-FINDINGS.md); its filters do not.
    pub fn new(sought: &[Sought], fit: bool) -> Self {
        let mut all: Vec<Burn> = Vec::new();
        for (satellite, s) in sought.iter().enumerate() { for (i, p) in s.model.parameters.iter().enumerate() {
            let Parameter::Timing(burner, limit) = *p else { continue };
            let Some([start, stop]) = burner.dates(s.model.forces) else { continue };
            let k = all.iter().position(|b| b.satellite == satellite && b.burner == burner).unwrap_or_else(|| {
                all.push(Burn { satellite, burner, driven: Driven::new(start, stop), bound: all.len() });
                all.len() - 1
            });
            all[k].driven.select(limit, true);
            let same = |b: &Burn| b.satellite < satellite && sought[b.satellite].model.parameters.iter().zip(sought[b.satellite].names).any(|(&q, name)| q == Parameter::Timing(b.burner, limit) && *name == s.names[i]);
            if let Some(first) = all.iter().find(|b| fit && same(b)).map(|b| b.bound) { all[k].bound = first; }
        } }
        Self(all)
    }

    /// Takes new values of the parameters of a satellite.
    pub fn set(&mut self, satellite: usize, parameters: &[Parameter], values: &[f64]) {
        for (p, &value) in parameters.iter().zip(values) {
            let Parameter::Timing(burner, limit) = *p else { continue };
            let Some(bound) = self.0.iter().find(|b| b.satellite == satellite && b.burner == burner).map(|b| b.bound) else { continue };
            Driven::set_all(&mut self.0.iter_mut().filter(|b| b.bound == bound).map(|b| &mut b.driven).collect::<Vec<_>>(), limit, value);
        }
    }

    /// The burns of a satellite.
    pub fn of(&self, satellite: usize) -> impl Iterator<Item = (Burner, &Driven)> { self.0.iter().filter(move |b| b.satellite == satellite).map(|b| (b.burner, &b.driven)) }
}

/// The first guess, as by `ParameterDrivenDateIntervalDetector`: how far a date is from the first one, or the duration.
pub(super) fn guess(forces: &Forces, burner: Burner, limit: Limit) -> Option<Guess> {
    let [start, stop] = burner.dates(forces)?;
    Some(if limit == Limit::Duration { Guess { limits: [0.0, f64::INFINITY], ..Guess::new(stop.since(start), 1.0) } } else { Guess::new(0.0, 1.0) })
}
