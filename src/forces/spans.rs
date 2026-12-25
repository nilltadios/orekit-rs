//! Values that hold up to a date, each followed by another one.
use crate::events::{Dates, Detector, Interval, Measure, Response};
use crate::time::Epoch;

/// A value for each date, which changes at some dates (`TimeSpanMap`).
#[derive(Clone, Debug)]
pub struct Spans<T> { first: T, later: Vec<(Epoch, T)> }

impl<T> Spans<T> {
    pub fn always(value: T) -> Self { Self { first: value, later: Vec::new() } }

    /// `first`, and then the others, each from its date on; `None` if the dates are not in order.
    pub fn new(first: T, later: Vec<(Epoch, T)>) -> Option<Self> { later.is_sorted_by(|a, b| a.0 < b.0).then_some(Self { first, later }) }

    pub fn at(&self, date: Epoch) -> &T { self.later.iter().rev().find(|s| s.0 <= date).map_or(&self.first, |s| &s.1) }
    /// The number of that value.
    pub fn number(&self, date: Epoch) -> usize { self.later.iter().rposition(|s| s.0 <= date).map_or(0, |i| i + 1) }
    pub fn values(&self) -> impl Iterator<Item = &T> { std::iter::once(&self.first).chain(self.later.iter().map(|s| &s.1)) }
    pub fn values_mut(&mut self) -> impl Iterator<Item = &mut T> { std::iter::once(&mut self.first).chain(self.later.iter_mut().map(|s| &mut s.1)) }

    /// Finds the dates of the changes, as Orekit does to restart the integration there (`EventDetectorsProvider`).
    pub fn detector(&self) -> Option<Detector> { corners(&self.later.iter().map(|s| s.0).collect::<Vec<_>>()) }
}

/// Finds dates, which are in order.
pub(crate) fn corners(dates: &[Epoch]) -> Option<Detector> {
    const LONGEST: f64 = 1.0e10;
    let gap = dates.windows(2).fold(LONGEST, |gap, d| gap.min(d[1].since(d[0]).abs()).min(d[0].since(d[1]).abs()));
    let measure = Measure::Dates(Dates::new(dates, gap / 2.0)?);
    let interval = if dates.len() < 2 { Interval::Constant(LONGEST) } else { Interval::Dates { dates: dates.to_vec(), gap } };
    Some(Detector { measure, interval, threshold: 1.0e-10, max_calls: 100, response: Response::Continue })
}
