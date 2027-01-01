//! Parameters that hold one after the other.
use super::{Dates, Driver};
use crate::errors::{Error, Orekit};
use crate::time::{Epoch, Timeline};

/// Collects values from some dates to others, as Orekit's `ParameterDriversSequenceBuilder`. A later value takes the place of those that were there.
#[derive(Clone, Debug)]
pub struct SequenceBuilder<D: Dates = Epoch> { name: String, scale: f64, limits: [f64; 2], values: Timeline<Option<D::Number>> }

impl SequenceBuilder {
    /// `default` holds wherever no other value does.
    pub fn new(name: &str, scale: f64, limits: [f64; 2], default: Option<f64>) -> Self { Self::made(name, scale, limits, default) }
}

impl<D: Dates> SequenceBuilder<D> {
    /// The same for any kind of numbers.
    pub fn made(name: &str, scale: f64, limits: [f64; 2], default: Option<D::Number>) -> Self { Self { name: name.into(), scale, limits, values: Timeline::always(default) } }

    /// A value from one date to another. It takes the place of all others if both are infinite, and with `None` there is no value.
    pub fn add(mut self, value: impl Into<Option<D::Number>>, from: Epoch, to: Epoch) -> Self {
        self.values.between(from, to, value.into());
        self
    }

    /// One parameter for each span. They are called `span-<name>-0` and so on, or only by the name if there is one.
    pub fn build(&self) -> Result<Sequence<D>, Error> {
        let spans = self.values.spans();
        let first = spans.iter().position(|s| s.1.is_some()).ok_or(Orekit::NoReferenceValuesSet)?;
        let single = !spans[first + 1..].iter().any(|s| s.1.is_some());
        let mut found = Vec::with_capacity(spans.len());
        let mut held = Timeline::always(None);
        for (k, &(start, value)) in spans.iter().enumerate().skip(first) {
            let next = spans.get(k + 1).map(|s| s.0);
            let end = next.unwrap_or(Epoch::FUTURE_INFINITY);
            let Some(value) = value else { if next.is_none() { break } else { return Err(Error::new(Orekit::MissingReferenceValue, [start.into(), end.into()])) } };
            if end < start { return Err(Error::new(Orekit::NonChronologicallySortedEntries, [start.into(), end.into(), start.since(end).into()])); }
            let number = found.len();
            let name = if single { self.name.clone() } else { format!("span-{}-{number}", self.name) };
            found.push(Driver { validity: [start, end], ..Driver::made(&name, value, self.scale, self.limits)? });
            held.between(start, end, Some(number));
        }
        Sequence::new(found, held.into_spans())
    }
}

/// Parameters of which one at a time is used, as Orekit's `ParameterDriversSequence`.
#[derive(Clone, Debug, PartialEq)]
pub struct Sequence<D: Dates = Epoch> {
    /// In the order of time.
    pub drivers: Vec<Driver<D>>,
    /// From when on which one is used.
    spans: Vec<(Epoch, Option<usize>)>,
    /// How many spans there are before the first parameter.
    before: usize,
}

impl<D: Dates> Sequence<D> {
    /// `held` has the numbers in `found`. As in Orekit, a parameter for no time at all is in the list, but it is never used, and the numbers of all later ones are then too small (finding F375).
    fn new(found: Vec<Driver<D>>, held: Vec<(Epoch, Option<usize>)>) -> Result<Self, Error> {
        let kept: Vec<usize> = held.iter().filter_map(|s| s.1).collect();
        // what holds until the infinite past never does
        let first = held.partition_point(|s| s.0 <= Epoch::PAST_INFINITY).max(1) - 1;
        let mut spans = Timeline::always(held[first].1);
        for &(from, number) in &held[first + 1..] { spans.after(from, number, false); }
        let spans: Vec<_> = spans.into_spans().into_iter().map(|(from, number)| (from, number.and_then(|n| kept.iter().position(|&k| k == n)))).collect();
        let before = spans.iter().position(|s| s.1.is_some()).ok_or(Orekit::NoCachedEntries)?;
        let drivers = found.into_iter().enumerate().filter(|(k, _)| kept.contains(k)).map(|(_, d)| d).collect();
        Ok(Self { drivers, spans, before })
    }

    /// The numbers of the parameters and the dates from which on they are used; the first date is the infinite past.
    pub fn spans(&self) -> &[(Epoch, Option<usize>)] { &self.spans }
    /// From when to when there are parameters.
    pub fn range(&self) -> [Epoch; 2] {
        let last = self.spans.iter().rposition(|s| s.1.is_some()).unwrap_or(self.before);
        [self.spans[self.before].0, self.spans.get(last + 1).map_or(Epoch::FUTURE_INFINITY, |s| s.0)]
    }

    /// The number of the parameter in each span as [`Self::number`] tells it, with the date from which on it holds.
    pub(crate) fn numbers(&self) -> impl Iterator<Item = (Epoch, Option<usize>)> { self.spans.iter().enumerate().map(|(k, s)| (s.0, k.checked_sub(self.before).filter(|n| *n < self.drivers.len()))) }

    /// The span at a date; at the date of a change it is the later one.
    fn span(&self, date: Epoch) -> usize { self.spans.partition_point(|s| s.0 <= date).max(1) - 1 }

    /// The parameter at a date, if there is one.
    pub fn at(&self, date: Epoch) -> Option<&Driver<D>> { self.spans[self.span(date)].1.map(|k| &self.drivers[k]) }

    /// The number of the parameter at a date, counted by the spans as Orekit's `getActiveDriverIndex` does: see [`Self::new`].
    pub fn number(&self, date: Epoch) -> Result<usize, Error> {
        let outside = || { let [from, to] = self.range(); Error::new(Orekit::OutOfRangeDate, [date.into(), from.into(), to.into()]) };
        self.span(date).checked_sub(self.before).filter(|k| *k < self.drivers.len()).ok_or_else(outside)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeOffset;

    fn at(seconds: i64) -> Epoch { Epoch(TimeOffset::new(seconds, 0)) }
    fn builder(default: Option<f64>) -> SequenceBuilder { SequenceBuilder::new("x", 0.125, Driver::POSITIVE, default) }

    #[test]
    fn spans() {
        let s = builder(None).add(1.0, at(0), at(20)).add(2.0, at(10), at(30)).build().unwrap();
        let names: Vec<_> = s.drivers.iter().map(|d| (d.name.as_str(), d.value(), d.validity)).collect();
        assert_eq!(names, [("span-x-0", 1.0, [at(0), at(10)]), ("span-x-1", 2.0, [at(10), at(30)])]);
        assert_eq!(s.at(at(10)).map(|d| d.value()), Some(2.0));
        assert_eq!((s.at(at(-1)), s.at(at(30))), (None, None));
        assert_eq!((s.number(at(9)), s.number(at(30))), (Ok(0), Err(Error::new(Orekit::OutOfRangeDate, [at(30).into(), at(0).into(), at(30).into()]))));
    }

    #[test]
    fn one_and_none() {
        let s = builder(Some(3.0)).build().unwrap();
        assert_eq!((s.drivers.len(), s.drivers[0].name.as_str(), s.range()), (1, "x", Driver::ALWAYS));
        assert_eq!(builder(None).build(), Err(Orekit::NoReferenceValuesSet.into()));
        assert_eq!(builder(None).add(1.0, at(0), at(1)).add(2.0, at(2), at(3)).build(), Err(Error::new(Orekit::MissingReferenceValue, [at(1).into(), at(2).into()])));
        assert_eq!(builder(None).add(1.0, at(0), at(0)).build(), Err(Orekit::NoCachedEntries.into()));
    }
}
