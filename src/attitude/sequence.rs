//! Attitude laws that follow each other when something happens (`AttitudesSequence`), for a satellite that moves by formula.
use super::table::between;
use super::Motion;
use crate::errors::{Error, Orekit};
use crate::events::{Detector, Fleet, Halt, Measure, Response, Scene, Search};
use crate::time::Epoch;

/// From one law, given by its number, to another when an event occurs.
#[derive(Clone, Debug)]
pub struct Switch {
    pub detector: Detector,
    /// Which changes of the measure count.
    pub increasing: bool,
    pub decreasing: bool,
    pub past: usize,
    pub future: usize,
    /// How long it takes (s). The transition starts at the event, also in a propagation backward. If 0, one law replaces the other at once, and the
    /// propagation starts anew after every event, as with `AttitudesSwitcher`.
    pub duration: f64,
    /// What it matches at both ends: 1 the rotations, 2 the rates too, 3 the accelerations too.
    pub conditions: usize,
}

pub struct Sequence<'a> {
    /// The law at the start of the propagation, which is the end of the sequence if that goes backward.
    pub first: usize,
    pub switches: &'a [Switch],
    /// The date that the attitude by a law has for a date, which can be rounded; it counts for transitions.
    pub dates: &'a dyn Fn(usize, Epoch) -> Epoch,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Failed {
    /// A switch depends on the attitude, or its duration makes no sense.
    Switch(usize),
    /// The propagation broke down.
    Lost(Halt),
    /// A transition from or to this date is shorter than the accuracy of its event; both follow.
    TooShort(Epoch, [f64; 2]),
}

impl From<Failed> for Error {
    fn from(why: Failed) -> Self {
        match why {
            Failed::Switch(_) => Self::refused("a switch depends on the attitude, or its duration makes no sense"),
            Failed::Lost(halt) => halt.why,
            Failed::TooShort(_, [window, threshold]) => Self::new(Orekit::TooShortTransitionTimeForAttitudesSwitch, [window.into(), threshold.into()]),
        }
    }
}

/// What holds between two dates.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Phase {
    Law(usize),
    /// The laws are asked at `asked`, their attitudes count for `dates`, and the transition holds within `range`.
    Turn { laws: [usize; 2], asked: [Epoch; 2], dates: [Epoch; 2], range: [Epoch; 2], conditions: usize },
}

/// Which law holds when.
#[derive(Clone, Debug)]
pub struct Timeline { first: Phase, later: Vec<(Epoch, Phase)> }

impl Timeline {
    fn phase(&self, date: Epoch) -> Phase { self.later.iter().rev().find(|p| p.0 <= date).map_or(self.first, |p| p.1) }

    /// The attitude at a date, given that by each law at any date.
    pub fn at(&self, date: Epoch, mut law: impl FnMut(usize, Epoch) -> Result<Motion, Error>) -> Result<Motion, Error> {
        match self.phase(date) {
            Phase::Law(k) => law(k, date),
            Phase::Turn { laws, range, .. } if date < range[0] => law(laws[0], date),
            Phase::Turn { laws, range, .. } if date > range[1] => law(laws[1], date),
            Phase::Turn { laws, asked, dates, conditions, .. } => between(&[(dates[0], law(laws[0], asked[0])?), (dates[1], law(laws[1], asked[1])?)], conditions, date),
        }
    }
}

impl Sequence<'_> {
    /// Propagates the first satellite of a fleet and notes when the laws change.
    pub fn run(&self, fleet: Fleet, scene: Scene, from: Epoch, to: Epoch) -> Result<Timeline, Failed> {
        let forward = to >= from;
        let detectors = self.switches.iter().enumerate().map(|(k, s)| {
            let mut d = s.detector.clone();
            if d.measure.turns() || !(s.duration >= 0.0 && s.duration.is_finite()) || !(1..=3).contains(&s.conditions) { return Err(Failed::Switch(k)); }
            // backward, the end of the transition is what comes first
            if s.duration == 0.0 { d.response = Response::Restart; } else if !forward && s.past != s.future { d.measure = Measure::Shifted { of: Box::new(d.measure), increasing: s.duration, decreasing: s.duration, keep_date: true }; }
            d.measure.check(matches!(fleet, Fleet::Kepler { .. } | Fleet::Tle(_))).map_err(|_| Failed::Switch(k))?;
            Ok(d)
        }).collect::<Result<Vec<_>, _>>()?;
        let search = Search { fleet, detectors: &detectors, scene, from, to, together: true };
        let mut line = Timeline { first: Phase::Law(self.first), later: Vec::new() };
        for event in search.occurrences().map_err(Failed::Lost)? {
            let (s, date) = (&self.switches[event.event], event.t);
            let wanted = if event.increasing { s.increasing } else { s.decreasing };
            // backward, a change at once from a law to itself takes back another change at the same date
            if !wanted || s.past == s.future && s.duration != 0.0 || line.phase(date) != Phase::Law(if forward { s.past } else { s.future }) { continue; }
            if s.duration == 0.0 {
                if forward { line.later.push((date, Phase::Law(s.future))); } else {
                    line.later.insert(0, (date, line.first));
                    line.first = Phase::Law(s.past);
                }
                continue;
            }
            let other = date.shifted(if forward { s.duration } else { -s.duration });
            let (start, end) = if forward { (date, other) } else { (other, date) };
            let dates = [(self.dates)(s.past, start), (self.dates)(s.future, end)];
            // on the side of the event it holds from or up to the date of the attitude
            let range = if forward { [dates[0], end] } else { [start, dates[1]] };
            let window = range[1].since(range[0]);
            if window < s.detector.threshold { return Err(Failed::TooShort(date, [window, s.detector.threshold])); }
            let turn = Phase::Turn { laws: [s.past, s.future], asked: [start, end], dates, range, conditions: s.conditions };
            if forward { line.later.extend([(start, turn), (end, Phase::Law(s.future))]); } else {
                line.later.splice(..0, [(start, turn), (end, line.first)]);
                line.first = Phase::Law(s.past);
            }
        }
        Ok(line)
    }
}
