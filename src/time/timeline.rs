//! What holds from one date to the next.
use super::Epoch;

/// A value for each date, which changes at some dates, as Orekit's `TimeSpanMap`: at the date of a change the later value holds.
///
/// As there, changes are looked for step by step from the last one used. This matters only after [`Timeline::between`] with dates in the wrong order, which leaves the changes out of order.
#[derive(Clone, Debug)]
pub struct Timeline<T> { /** With the dates from which on they hold; that of the first is the infinite past. */ spans: Vec<(Epoch, T)>, at: usize }

impl<T: Clone> Timeline<T> {
    pub fn always(value: T) -> Self { Self { spans: vec![(Epoch::PAST_INFINITY, value)], at: 0 } }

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

    /// Lets the value there hold only until `date`, and another one from then on.
    fn split(&mut self, date: Epoch, value: T) {
        if self.at > 0 && self.spans[self.at].0 == date { self.spans[self.at].1 = value; } else { self.at += 1; self.spans.insert(self.at, (date, value)); }
    }

    /// Another value from a date up to the next change, or for ever if `erase` takes all later changes away.
    pub fn after(&mut self, date: Epoch, value: T, erase: bool) {
        self.locate(date);
        if erase { self.spans.truncate(self.at + 1); }
        self.split(date, value);
    }

    /// Another value before a date, back to the previous change, or from ever if `erase` takes all earlier changes away.
    pub fn before(&mut self, date: Epoch, value: T, erase: bool) {
        self.locate(date);
        if erase { self.spans.drain(..self.at); self.spans[0].0 = Epoch::PAST_INFINITY; self.at = 0; }
        if self.at > 0 && self.spans[self.at].0 == date { self.at -= 1; self.spans[self.at].1 = value; } else {
            let old = std::mem::replace(&mut self.spans[self.at].1, value);
            self.spans.insert(self.at + 1, (date, old));
        }
    }

    /// Another value between two dates. The infinite past and future stand for no date.
    pub fn between(&mut self, from: Epoch, to: Epoch, value: T) {
        match (from == Epoch::PAST_INFINITY, to == Epoch::FUTURE_INFINITY) {
            (true, true) => *self = Self::always(value),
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
