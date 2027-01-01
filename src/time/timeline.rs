//! What holds from one date to the next.
use super::Epoch;
use crate::errors::{Error, Orekit};

/// How many values are kept at most, and for how long (s) from the first change to the last one; and which ones are given up first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits { pub count: usize, pub range: f64, pub give_up: GiveUp }

/// Which value is given up when there are too many (`ExpungePolicy`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GiveUp { Earliest, Latest, /** The one farther away from the last change. */ Farthest }

impl Default for Limits { fn default() -> Self { Self { count: usize::MAX, range: f64::INFINITY, give_up: GiveUp::Farthest } } }

/// A change that would pass by another one.
#[cold]
pub(super) fn collision(from: Epoch, to: Epoch, other: Epoch) -> Error { Error::new(Orekit::TransitionDatesCollision, [from, to, other].map(Into::into)) }

/// A value that is not kept any more.
#[cold]
pub(super) fn given_up(date: Epoch) -> Error { Error::new(Orekit::ExpungedSpan, [date.into()]) }

impl Limits {
    /// Given the dates of the first and the last change: whether to give up a value, and if so whether that is the first one.
    pub(super) fn exceeded(&self, count: usize, [first, last]: [Epoch; 2], at: Epoch) -> Option<bool> {
        (count > self.count || last.since(first) > self.range).then(|| match self.give_up { GiveUp::Earliest => true, GiveUp::Latest => false, GiveUp::Farthest => at.since(first) >= last.since(at) })
    }
}

/// Between which dates the values are still known.
pub(super) const ALWAYS: [Epoch; 2] = [Epoch::PAST_INFINITY, Epoch::FUTURE_INFINITY];

/// A value for each date, which changes at some dates, as Orekit's `TimeSpanMap`: at the date of a change the later value holds.
///
/// As there, changes are looked for step by step from the last one used. This matters only after [`Timeline::between`] with dates in the wrong order, which leaves the changes out of order.
#[derive(Clone, Debug)]
pub struct Timeline<T> { /** With the dates from which on they hold; that of the first is the infinite past. */ spans: Vec<(Epoch, T)>, at: usize, limits: Limits, known: [Epoch; 2] }

impl<T: Clone> Timeline<T> {
    pub fn always(value: T) -> Self { Self { spans: vec![(Epoch::PAST_INFINITY, value)], at: 0, limits: Limits::default(), known: ALWAYS } }

    /// The values and the dates from which on they hold.
    pub fn spans(&self) -> &[(Epoch, T)] { &self.spans }
    pub fn into_spans(self) -> Vec<(Epoch, T)> { self.spans }

    fn end(&self, i: usize) -> Epoch { self.spans.get(i + 1).map_or(Epoch::FUTURE_INFINITY, |s| s.0) }

    fn locate(&mut self, date: Epoch) {
        while self.at > 0 && self.spans[self.at].0 > date { self.at -= 1; }
        while self.at + 1 < self.spans.len() && self.end(self.at) <= date { self.at += 1; }
    }

    /// Where the next search starts, as an index of [`Self::spans`].
    pub(crate) fn place(&self) -> usize { self.at }

    /// The value at a date.
    pub fn get(&mut self, date: Epoch) -> &T { self.locate(date); &self.spans[self.at].1 }

    /// The same, or an error if a value for that date has been given up.
    pub fn find(&mut self, date: Epoch) -> Result<&T, Error> { if date.0.is_nan() || date < self.known[0] || date > self.known[1] { Err(given_up(date)) } else { Ok(self.get(date)) } }

    /// Gives up values from now on when there are too many. What was given up before counts as known again, as in Orekit (`configureExpunge`).
    pub fn limit(&mut self, limits: Limits) { (self.limits, self.known) = (limits, ALWAYS); }

    fn give_up(&mut self, at: Epoch) {
        while self.spans.len() > 1 && let Some(earliest) = self.limits.exceeded(self.spans.len(), [self.spans[1].0, self.spans[self.spans.len() - 1].0], at) {
            if earliest {
                self.known[0] = self.known[0].max(self.spans[1].0);
                self.spans.remove(0);
                self.spans[0].0 = Epoch::PAST_INFINITY;
                self.at = self.at.saturating_sub(1);
            } else if let Some((date, _)) = self.spans.pop() {
                self.known[1] = self.known[1].min(date);
                self.at = self.at.min(self.spans.len() - 1);
            }
        }
    }

    /// Moves the change number `k`, counted from 0, to another date (`Transition.resetDate`). At an infinite one it takes the value before or after it away. If it meets other changes, `erase` takes them away with the
    /// values between; otherwise it changes nothing.
    pub fn move_change(&mut self, k: usize, to: Epoch, erase: bool) -> Result<(), Error> {
        let k = k + 1;
        if to > self.spans[k].0 {
            let met = self.spans[k + 1..].iter().take_while(|s| s.0 <= to).count();
            if met > 0 && !erase { return Err(collision(self.spans[k].0, to, self.spans[k + 1].0)); }
            self.spans.drain(k..k + met);
            self.spans[k].0 = to;
            if to == Epoch::FUTURE_INFINITY { self.spans.truncate(k); }
            self.at = k - 1;
        } else {
            let met = self.spans[1..k].iter().rev().take_while(|s| s.0 >= to).count();
            if met > 0 && !erase { return Err(collision(self.spans[k].0, to, self.spans[k - 1].0)); }
            self.spans.drain(k - met..k);
            self.at = k - met;
            self.spans[self.at].0 = to;
            if to == Epoch::PAST_INFINITY { self.spans.drain(..self.at); self.at = 0; }
        }
        Ok(())
    }

    /// What holds from one date to another: without the changes up to the first date and after the second one.
    pub fn range(&mut self, from: Epoch, to: Epoch) -> Self {
        self.locate(from);
        let mut range = Self::always(self.spans[self.at].1.clone());
        for (date, value) in self.spans[self.at + 1..].iter().take_while(|s| s.0 <= to) { range.after(*date, value.clone(), false); }
        range
    }

    /// Lets the value there hold only until `date`, and another one from then on.
    fn split(&mut self, date: Epoch, value: T) {
        if self.at > 0 && self.spans[self.at].0 == date { self.spans[self.at].1 = value; } else { self.at += 1; self.spans.insert(self.at, (date, value)); }
    }

    /// Another value from a date up to the next change, or for ever if `erase` takes all later changes away.
    pub fn after(&mut self, date: Epoch, value: T, erase: bool) {
        self.locate(date);
        if erase { self.spans.truncate(self.at + 1); }
        self.split(date, value);
        self.give_up(date);
    }

    /// Another value before a date, back to the previous change, or from ever if `erase` takes all earlier changes away.
    pub fn before(&mut self, date: Epoch, value: T, erase: bool) {
        self.locate(date);
        if erase { self.spans.drain(..self.at); self.spans[0].0 = Epoch::PAST_INFINITY; self.at = 0; }
        if self.at > 0 && self.spans[self.at].0 == date { self.at -= 1; self.spans[self.at].1 = value; } else {
            let old = std::mem::replace(&mut self.spans[self.at].1, value);
            self.spans.insert(self.at + 1, (date, old));
        }
        self.give_up(date);
    }

    /// Another value between two dates. The infinite past and future stand for no date.
    pub fn between(&mut self, from: Epoch, to: Epoch, value: T) {
        match (from == Epoch::PAST_INFINITY, to == Epoch::FUTURE_INFINITY) {
            (true, true) => { self.spans = vec![(Epoch::PAST_INFINITY, value)]; self.at = 0; }
            (true, false) => self.before(to, value, true),
            (false, true) => self.after(from, value, true),
            _ => {
                self.locate(from);
                let mut last = self.at;
                while last + 1 < self.spans.len() && self.end(last) <= to { last += 1; }
                let next = (to, self.spans[last].1.clone());
                self.spans.drain(self.at + 1..=last);
                self.split(from, value);
                self.spans.insert(self.at + 1, next);
                self.give_up(from.shifted(0.5 * to.since(from)));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeOffset;

    fn at(seconds: i64) -> Epoch { Epoch(TimeOffset::new(seconds, 0)) }

    #[test]
    fn unknown_date_is_beyond_the_known_span() {
        let mut t = Timeline::always(1);
        t.after(at(1000), 2, false);
        assert!(t.find(Epoch(TimeOffset::NAN)).is_err());
        assert_eq!(t.find(Epoch::FUTURE_INFINITY), Ok(&2));
    }

    #[test]
    fn unknown_field_date_is_beyond_the_known_span() {
        let t = crate::time::FieldSpans::<_, f64>::always(1);
        assert!(t.find(&Epoch(TimeOffset::NAN).into()).is_err());
        assert_eq!(t.find(&Epoch::FUTURE_INFINITY.into()), Ok(&1));
    }

    #[test]
    fn changes() {
        let mut t = Timeline::always('a');
        t.between(at(10), at(20), 'b');
        t.between(at(15), at(30), 'c');
        assert_eq!(t.spans(), [(Epoch::PAST_INFINITY, 'a'), (at(10), 'b'), (at(15), 'c'), (at(30), 'a')]);
        t.before(at(15), 'd', false);
        t.after(at(20), 'e', true);
        assert_eq!(t.spans(), [(Epoch::PAST_INFINITY, 'a'), (at(10), 'd'), (at(15), 'c'), (at(20), 'e')]);
        // a value that ends before it starts is never found from outside
        t.between(at(14), at(12), 'f');
        assert_eq!(t.spans().len(), 6);
        for (second, value) in [(9, 'a'), (11, 'd'), (13, 'd'), (14, 'd'), (15, 'c'), (99, 'e')] { assert_eq!(*t.get(at(second)), value, "{second}"); }
        t.before(at(15), 'g', true);
        assert_eq!(t.spans()[..2], [(Epoch::PAST_INFINITY, 'g'), (at(15), 'c')]);
    }
}
