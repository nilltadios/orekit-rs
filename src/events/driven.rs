//! A time interval whose limits can be adjusted (`ParameterDrivenDateIntervalDetector`).
use super::{Detector, Interval, Measure};
use crate::math::fast;
use crate::time::Epoch;

/// What describes the interval: two dates as seconds from their first values, the date in the middle likewise, and the duration (s).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limit { Start, Stop, Median, Duration }

impl Limit {
    pub(crate) const ALL: [Self; 4] = [Self::Start, Self::Stop, Self::Median, Self::Duration];

    /// What a change of this one moves, if it is selected, and by how much.
    pub(crate) fn moves(self, delta: f64) -> [(Self, f64); 2] {
        use Limit::*;
        match self {
            Start => [(Median, 0.5 * delta), (Duration, -delta)],
            Stop => [(Median, 0.5 * delta), (Duration, delta)],
            Median => [(Start, delta), (Stop, delta)],
            Duration => [(Start, -(0.5 * delta)), (Stop, 0.5 * delta)],
        }
    }
}

/// The interval from a start to a stop, or around the middle. A change of one of the four that is selected moves the others
/// that depend on it, by the same rules as in Orekit; the others can be set, too, but then nothing else changes.
#[derive(Clone, Copy, Debug)]
pub struct Driven { start: Epoch, stop: Epoch, values: [f64; 4], selected: [bool; 4] }

impl Driven {
    pub fn new(start: Epoch, stop: Epoch) -> Self {
        let duration = stop.since(start);
        Self { start, stop, values: [0.0, 0.0, 0.0, duration], selected: [false; 4] }
    }
    pub fn around(median: Epoch, duration: f64) -> Self { Self::new(median.shifted(-0.5 * duration), median.shifted(0.5 * duration)) }

    /// `false`, without effect, if a date at a limit and the middle or the duration would be selected at once, which Orekit refuses.
    pub fn select(&mut self, limit: Limit, on: bool) -> bool {
        let mut selected = self.selected;
        selected[limit as usize] = on;
        let fine = !((selected[0] || selected[1]) && (selected[2] || selected[3]));
        if fine { self.selected = selected; }
        fine
    }

    /// The duration that it had first (s).
    pub(crate) fn first_duration(&self) -> f64 { self.stop.since(self.start) }

    pub fn value(&self, limit: Limit) -> f64 { self.values[limit as usize] }
    /// Changes one value and nothing else, and says by how much.
    pub(crate) fn put(&mut self, limit: Limit, value: f64) -> f64 {
        let old = std::mem::replace(&mut self.values[limit as usize], if limit == Limit::Duration { fast::max(value, 0.0) } else { value });
        self.value(limit) - old
    }

    /// A duration is not less than 0.
    pub fn set(&mut self, limit: Limit, value: f64) { Self::set_all(&mut [self], limit, value); }

    /// Sets a limit of several intervals whose limits are bound to each other, as Orekit does with those of the same names: a change of one moves the others for all of them, one interval after the other.
    pub(crate) fn set_all(all: &mut [&mut Self], limit: Limit, value: f64) { for i in 0..all.len() { Self::set_one(all, i, limit, value); } }

    fn set_one(all: &mut [&mut Self], i: usize, limit: Limit, value: f64) {
        let delta = all[i].put(limit, value);
        if !all[i].selected[limit as usize] { return; }
        for (other, share) in limit.moves(delta) {
            let moved = all[i].value(other) + share;
            for d in all.iter_mut() { d.put(other, moved); }
        }
    }

    /// The duration before any change (s).
    pub(crate) fn length(&self) -> f64 { self.stop.since(self.start) }
    pub(crate) fn is_selected(&self, limit: Limit) -> bool { self.selected[limit as usize] }
    /// The same with other values, which need not fit together.
    pub(crate) fn with_values(self, values: [f64; 4]) -> Self { Self { values, ..self } }

    pub fn dates(&self) -> [Epoch; 2] { [self.start.shifted(self.values[0]), self.stop.shifted(self.values[1])] }

    /// Positive between the present dates. As in Orekit, the checks are chosen for the first dates, so an interval that has moved
    /// away from them can be missed.
    pub fn detector(&self) -> Detector {
        let [from, to] = self.dates();
        let mut dates = vec![self.start, self.stop];
        dates.sort();
        dates.dedup();
        let gap = dates.windows(2).fold(1.0e10, |gap, d| fast::min(gap, d[1].since(d[0])));
        Detector { interval: Interval::Dates { dates, gap }, threshold: 1.0e-10, ..Detector::new(Measure::Between(from, to)) }
    }
}
