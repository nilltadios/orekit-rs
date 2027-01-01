//! Values that hold up to a date, each followed by another one.
use crate::errors::Error;
use crate::events::{Dates, Detector, Interval, Measure, Response};
use crate::time::Epoch;

/// A value for each date, which changes at some dates (`TimeSpanMap`).
#[derive(Clone, Debug)]
pub struct Spans<T> { first: T, later: Vec<(Epoch, T)> }

impl<T> Spans<T> {
    pub fn always(value: T) -> Self { Self { first: value, later: Vec::new() } }

    /// `first`, and then the others, each from its date on; an error if the dates are not in order.
    pub fn new(first: T, later: Vec<(Epoch, T)>) -> Result<Self, Error> {
        if later.is_sorted_by(|a, b| a.0 < b.0) { Ok(Self { first, later }) } else { Err(Error::refused("dates of changes that are not in order")) }
    }

    /// All with their dates in order, of which that of the first does not matter. There must be one.
    pub(super) fn of(mut spans: impl Iterator<Item = (Epoch, T)>) -> Self { Self { first: spans.next().expect("one value for all dates").1, later: spans.collect() } }

    pub fn at(&self, date: Epoch) -> &T { self.later.iter().rev().find(|s| s.0 <= date).map_or(&self.first, |s| &s.1) }
    /// The number of that value.
    pub fn number(&self, date: Epoch) -> usize { self.later.iter().rposition(|s| s.0 <= date).map_or(0, |i| i + 1) }
    /// The dates of the changes.
    pub fn dates(&self) -> Vec<Epoch> { self.later.iter().map(|s| s.0).collect() }
    pub fn values(&self) -> impl Iterator<Item = &T> { std::iter::once(&self.first).chain(self.later.iter().map(|s| &s.1)) }

    /// Finds the dates of the changes, as Orekit does to restart the integration there (`EventDetectorsProvider`).
    pub fn detector(&self) -> Result<Detector, Error> { corners(&self.dates()) }
}

/// Finds dates, which are in order.
pub(crate) fn corners(dates: &[Epoch]) -> Result<Detector, Error> {
    const LONGEST: f64 = 1.0e10;
    let gap = dates.windows(2).fold(LONGEST, |gap, d| gap.min(d[1].since(d[0]).abs()).min(d[0].since(d[1]).abs()));
    let measure = Measure::Dates(Dates::new(dates, gap / 2.0)?);
    let interval = if dates.len() < 2 { Interval::Constant(LONGEST) } else { Interval::Dates { dates: dates.to_vec(), gap } };
    Ok(Detector { measure, interval, threshold: 1.0e-10, max_calls: 100, response: Response::Continue })
}
