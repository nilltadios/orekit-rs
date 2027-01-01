//! What holds from one date to the next, for dates with derivatives.
use super::timeline::{collision, given_up, Limits, ALWAYS};
use super::{Epoch, FieldEpoch};
use crate::errors::Error;
use crate::math::scalar::Scalar;

/// A value for each date, which changes at some dates, as Orekit's `FieldTimeSpanMap`. At the date of a change the later value holds.
///
/// Only the dates without their derivatives say which value holds. A change replaces another one only if their dates also have the same derivatives, though: as in
/// Orekit, `value` is never found after [`FieldSpans::change_before`] at a date that has other derivatives than that of the last change before it.
#[derive(Clone, Debug)]
pub struct FieldSpans<V, T> { first: V, later: Vec<(FieldEpoch<T>, V)>, limits: Limits, known: [Epoch; 2] }

impl<V, T: Scalar> FieldSpans<V, T> {
    pub fn always(value: V) -> Self { Self { first: value, later: Vec::new(), limits: Limits::default(), known: ALWAYS } }

    /// How many values there are.
    pub fn count(&self) -> usize { self.later.len() + 1 }

    /// The number of the value that holds at a date.
    pub fn number(&self, at: &FieldEpoch<T>) -> usize { self.later.partition_point(|l| l.0.is_before_or_equal_to(at)) }
    pub fn get(&self, number: usize) -> Option<&V> { if number == 0 { Some(&self.first) } else { self.later.get(number - 1).map(|l| &l.1) } }
    fn get_mut(&mut self, number: usize) -> &mut V { if number == 0 { &mut self.first } else { &mut self.later[number - 1].1 } }
    pub fn at(&self, at: &FieldEpoch<T>) -> &V { let k = self.number(at); if k == 0 { &self.first } else { &self.later[k - 1].1 } }

    /// The same, or an error if a value for that date has been given up.
    pub fn find(&self, at: &FieldEpoch<T>) -> Result<&V, Error> { if at.date.0.is_nan() || at.date < self.known[0] || at.date > self.known[1] { Err(given_up(at.date)) } else { Ok(self.at(at)) } }

    /// Gives up values from now on when there are too many, see [`super::Timeline::limit`].
    pub fn limit(&mut self, limits: Limits) { (self.limits, self.known) = (limits, ALWAYS); }

    fn give_up(&mut self, at: Epoch) {
        while let (Some(first), Some(last)) = (self.later.first(), self.later.last()) && let Some(earliest) = self.limits.exceeded(self.count(), [first.0.date, last.0.date], at) {
            if earliest {
                let (date, value) = self.later.remove(0);
                self.known[0] = self.known[0].max(date.date);
                self.first = value;
            } else if let Some((date, _)) = self.later.pop() { self.known[1] = self.known[1].min(date.date); }
        }
    }

    /// Moves the change number `k`, counted from 0, to another date, see [`super::Timeline::move_change`].
    pub fn move_change(&mut self, k: usize, to: FieldEpoch<T>, erase: bool) -> Result<(), Error> {
        if to.date > self.later[k].0.date {
            let met = self.later[k + 1..].iter().take_while(|l| l.0.date <= to.date).count();
            if met > 0 && !erase { return Err(collision(self.later[k].0.date, to.date, self.later[k + 1].0.date)); }
            self.later.drain(k..k + met);
            self.later[k].0 = to;
            if to.date == Epoch::FUTURE_INFINITY { self.later.truncate(k); }
        } else {
            let met = self.later[..k].iter().rev().take_while(|l| l.0.date >= to.date).count();
            if met > 0 && !erase { return Err(collision(self.later[k].0.date, to.date, self.later[k - 1].0.date)); }
            self.later.drain(k - met..k);
            self.later[k - met].0 = to;
            if to.date == Epoch::PAST_INFINITY && let Some((_, value)) = self.later.drain(..=k - met).next_back() { self.first = value; }
        }
        Ok(())
    }

    /// All values in the order of time.
    pub fn values(&self) -> impl DoubleEndedIterator<Item = &V> { std::iter::once(&self.first).chain(self.later.iter().map(|l| &l.1)) }
    /// The dates from which on the second, the third and all other values hold.
    pub fn changes(&self) -> impl DoubleEndedIterator<Item = &FieldEpoch<T>> { self.later.iter().map(|l| &l.0) }

    /// The number of the value at a date, and whether it holds exactly from there.
    fn locate(&self, at: &FieldEpoch<T>) -> (usize, bool) { let k = self.number(at); (k, k > 0 && self.later[k - 1].0 == *at) }

    /// Another value from a date up to the next change, or for ever if `erase` takes all later changes away.
    pub fn change_after(&mut self, at: FieldEpoch<T>, value: V, erase: bool) {
        let (k, there) = self.locate(&at);
        if erase { self.later.truncate(k); }
        if there { self.later[k - 1].1 = value; } else { self.later.insert(k, (at, value)); }
        self.give_up(at.date);
    }
}

impl<V: Clone, T: Scalar> FieldSpans<V, T> {
    /// Another value before a date, back to the previous change, or from ever if `erase` takes all earlier changes away.
    pub fn change_before(&mut self, at: FieldEpoch<T>, value: V, erase: bool) {
        let (mut k, mut there) = self.locate(&at);
        if erase && k > 0 {
            self.first = self.later[k - 1].1.clone();
            self.later.drain(..k);
            (k, there) = (0, false);
        }
        if there { *self.get_mut(k - 1) = value; } else {
            let after = std::mem::replace(self.get_mut(k), value);
            self.later.insert(k, (at, after));
        }
        self.give_up(at.date);
    }

    /// Another value between two dates, the first of which is not after the second. The infinite past and future stand for no date.
    pub fn change_between(&mut self, from: FieldEpoch<T>, to: FieldEpoch<T>, value: V) {
        match (from.date == FieldEpoch::<T>::PAST_INFINITY.date, to.date == FieldEpoch::<T>::FUTURE_INFINITY.date) {
            (true, true) => { self.first = value; self.later.clear(); }
            (true, false) => self.change_before(to, value, true),
            (false, true) => self.change_after(from, value, true),
            _ => {
                let ((k, there), last) = (self.locate(&from), self.number(&to));
                let after = (to, self.at(&to).clone());
                if last > k { self.later.drain(k..last); }
                if there { self.later[k - 1].1 = value; self.later.insert(k, after); } else { self.later.splice(k..k, [(from, value), after]); }
                self.give_up(from.date.shifted(0.5 * to.date.since(from.date)));
            }
        }
    }

    /// What holds from one date to another: without the changes up to the first date and after the second one.
    pub fn range(&self, from: &FieldEpoch<T>, to: &FieldEpoch<T>) -> Self {
        let k = self.number(from);
        let mut range = Self::always(self.at(from).clone());
        for (at, value) in self.later[k..].iter().take_while(|l| l.0.is_before_or_equal_to(to)) { range.change_after(*at, value.clone(), false); }
        range
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::time::Epoch;

    #[test]
    fn values_change_at_dates() {
        let at = |t: f64| FieldEpoch::<Gradient<1>>::from(Epoch::J2000.shifted(t));
        let mut spans = FieldSpans::always('a');
        spans.change_after(at(0.0), 'b', false);
        spans.change_before(at(-10.0), 'c', false);
        spans.change_between(at(5.0), at(8.0), 'd');
        assert_eq!(spans.values().collect::<String>(), "cabdb");
        assert_eq!([-11.0, -10.0, 0.0, 5.0, 8.0].map(|t| *spans.at(&at(t))), ['c', 'a', 'b', 'd', 'b']);
        assert_eq!(spans.range(&at(-1.0), &at(6.0)).values().collect::<String>(), "abd");
        spans.change_before(at(5.0), 'e', true);
        assert_eq!((spans.values().collect::<String>(), spans.changes().count()), ("edb".into(), 2));
        // the same date with another derivative does not replace the change, and leaves the value no time
        spans.change_before(FieldEpoch::after(at(5.0).date, Gradient::variable(0, 0.0)), 'f', false);
        assert_eq!((spans.values().collect::<String>(), *spans.at(&at(4.9)), *spans.at(&at(5.0))), ("efdb".into(), 'e', 'd'));
    }
}
