//! Dates with derivatives, as Orekit's `FieldAbsoluteDate`: the base of everything that is computed with derivatives by the date or by parameters it depends on.
use super::{codes, Date, DateTime, Epoch, FieldScale, Scale, TimeOffset, Unit, JULIAN_DAY, JULIAN_YEAR};
use crate::math::vector::linear_combination;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use std::cmp::Ordering;

const JULIAN_ORIGIN: Date = Date { year: -4712, month: 1, day: 1 };
const GPS_ORIGIN: Date = Date { year: 1980, month: 1, day: 6 };
const BESSELIAN_YEAR: f64 = 365.242198781 * JULIAN_DAY;
/// From the Julian date to the modified one.
const JULIAN_TO_MODIFIED: f64 = 2400000.5;

/// An instant with derivatives: the exact date, and a number that is zero and whose derivatives are those of the date (s).
///
/// Everything that asks only for the date, like comparisons and calendars, is there for `date`; only `==` also looks at the derivatives.
#[derive(Clone, Copy, Debug)]
pub struct FieldEpoch<T> { pub date: Epoch, pub shift: T }

/// Equal dates with the same derivatives, up to one unit in the last place for the partial derivatives of a [`Gradient`](crate::math::gradient::Gradient).
impl<T: Scalar> PartialEq for FieldEpoch<T> {
    fn eq(&self, other: &Self) -> bool { self.date == other.date && self.shift.addendum().same(other.shift.addendum()) }
}

/// The date without derivatives.
impl<T: Scalar> From<Epoch> for FieldEpoch<T> { fn from(date: Epoch) -> Self { Self { date, shift: T::ZERO } } }

impl<T: Scalar> FieldEpoch<T> {
    pub const PAST_INFINITY: Self = Self { date: Epoch(TimeOffset::NEG_INFINITY), shift: T::ZERO };
    pub const FUTURE_INFINITY: Self = Self { date: Epoch(TimeOffset::POS_INFINITY), shift: T::ZERO };

    /// The date some seconds after one without derivatives. A first derivative of one makes the date the variable.
    pub fn after(date: Epoch, elapsed: T) -> Self { Self { date: date.shifted(elapsed.value()), shift: elapsed.addendum() } }

    /// The date that is read in a scale.
    pub fn from_reading(reading: &DateTime, scale: Scale) -> Self { scale.to_epoch(reading).into() }

    /// The date that a clock in the scale shows some seconds after what it shows at a reference, whose derivatives are lost, as in Orekit. None if the time of the day
    /// is less than half a unit in the last place before midnight.
    pub fn from_apparent(reference: &Self, offset: f64, scale: Scale) -> Option<Self> {
        Some(Self::from_reading(&reference.reading(scale).later(TimeOffset::from_f64(offset))?, scale))
    }

    /// From a day counted from the one that begins on -4712-01-01T12:00:00, and the seconds since its noon.
    pub fn from_julian_date(day: i32, since_noon: T, scale: Scale) -> Self { Self::from_day(JULIAN_ORIGIN, day, 12, since_noon, scale) }

    /// The same where the date in `scale` is found by the offset of both scales at the same reading of `pivot`, for scales whose own offset needs the date.
    pub fn from_julian_date_by(day: i32, since_noon: T, scale: &FieldScale<T>, pivot: &FieldScale<T>) -> Self {
        let date = Self::from_julian_date(day, since_noon, pivot.scale());
        date.shifted_by((scale.offset_from_tai(&date) - pivot.offset_from_tai(&date)) * -1.0)
    }

    /// From a day counted from 1858-11-17 and the seconds since its midnight.
    pub fn from_modified_julian_date(day: i32, in_day: T, scale: Scale) -> Self { Self::from_day(Date::from_mjd(0), day, 0, in_day, scale) }

    /// From a week of GPS and the milliseconds since it began. `scale` is that of GPS or of another system that counts in the same way.
    pub fn from_gps(week: i32, milliseconds: T, scale: Scale) -> Self {
        let day = (milliseconds.value() / (1000.0 * JULIAN_DAY)).floor() as i32;
        Self::from_day(GPS_ORIGIN, week.wrapping_mul(7).wrapping_add(day), 0, milliseconds / 1000.0 - f64::from(day) * JULIAN_DAY, scale)
    }

    fn from_day(origin: Date, day: i32, hour: i32, seconds: T, scale: Scale) -> Self {
        let date = Date::from_j2000_day(origin.j2000_day().wrapping_add(day));
        Self::from_reading(&DateTime { date, hour, minute: 0, second: TimeOffset::ZERO }, scale).shifted_by(seconds)
    }

    /// From a year with fractions that counts Julian years from J2000.0.
    pub fn from_julian_epoch(year: T) -> Self { Self::from(Epoch::J2000).shifted_by((year - 2000.0) * JULIAN_YEAR) }

    /// From a year with fractions that counts Besselian years from B1900.0.
    pub fn from_besselian_epoch(year: T) -> Self {
        Self::from(Epoch::J2000).shifted_by((year - 1900.0) * BESSELIAN_YEAR + (JULIAN_DAY * -36525.0 + JULIAN_DAY * 0.31352))
    }

    /// From an unsegmented binary time code; see [`codes::unsegmented`]. An epoch agreed on keeps its derivatives.
    pub fn from_unsegmented(preamble: [u8; 2], time: &[u8], epoch: Option<Self>) -> Result<Self, String> {
        let date = codes::unsegmented(preamble, time, epoch.map(|e| e.date))?;
        Ok(Self { date, shift: epoch.filter(|_| preamble[0] & 0x70 == 0x20).map_or(T::ZERO, |e| e.shift) })
    }

    /// The date in the middle of two others.
    pub fn median(a: &Self, b: &Self) -> Self { Self { date: Epoch((b.date.0 + a.date.0).div(2)), shift: (b.shift + a.shift) * 0.5 } }

    /// The date with a time of its own as well, by which numbers of it have their first derivative. As in Orekit, the partial derivatives of the date itself are lost.
    pub fn moving(&self) -> FieldEpoch<Derivative1<T>> { self.with(Derivative1 { v: self.shift, d: T::ONE }) }

    /// The same for two derivatives.
    pub fn accelerating(&self) -> FieldEpoch<Derivative2<T>> { self.with(Derivative2 { v: self.shift, d: T::ONE, dd: T::ZERO }) }

    fn with<U: Scalar>(&self, shift: U) -> FieldEpoch<U> { FieldEpoch::from(self.date).shifted_by(shift) }

    pub fn shifted(&self, seconds: f64) -> Self { self.shifted_exact(TimeOffset::from_f64(seconds)) }
    pub fn shifted_exact(&self, offset: TimeOffset) -> Self { Self { date: self.date.shifted_exact(offset), shift: self.shift } }

    /// The date some seconds later, with their derivatives.
    pub fn shifted_by(&self, seconds: T) -> Self { Self { date: self.date.shifted(seconds.value()), shift: self.shift + seconds.addendum() } }

    /// Seconds since another date, with the derivatives of both.
    pub fn since(&self, other: &Self) -> T { self.shift - other.shift + self.date.since(other.date) }

    /// Seconds since a date without derivatives.
    pub fn since_epoch(&self, other: Epoch) -> T { self.shift + self.date.since(other) }

    /// The value of [`FieldEpoch::since`] as a whole number of units; the derivatives are per second all the same.
    pub fn since_in(&self, other: &Self, unit: Unit) -> T { self.shift - other.shift + self.date.since_exact(other.date).rounded(unit) as f64 }

    /// The same since a date without derivatives.
    pub fn since_epoch_in(&self, other: Epoch, unit: Unit) -> T { self.shift + self.date.since_exact(other).rounded(unit) as f64 }

    /// The difference of what a clock in the scale shows at both dates. The derivatives of the scale do not count.
    pub fn apparently_since(&self, other: &Self, scale: Scale) -> T { self.shift - other.shift + self.date.apparently_since(other.date, scale).to_f64() }

    pub fn compare(&self, other: &Self) -> Ordering { compare(self.date, other.date) }
    pub fn is_before(&self, other: &Self) -> bool { self.compare(other).is_lt() }
    pub fn is_after(&self, other: &Self) -> bool { self.compare(other).is_gt() }
    pub fn is_before_or_equal_to(&self, other: &Self) -> bool { self.compare(other).is_le() }
    pub fn is_after_or_equal_to(&self, other: &Self) -> bool { self.compare(other).is_ge() }

    /// Whether the dates differ by less than this (s).
    pub fn is_close_to(&self, other: &Self, tolerance: f64) -> bool { self.date.since(other.date).abs() < tolerance }

    /// Whether the date is between two others, which may be in any order, and is neither of them.
    pub fn is_between(&self, a: &Self, b: &Self) -> bool {
        let (first, last) = if a.is_before(b) { (a, b) } else { (b, a) };
        self.is_after(first) && self.is_before(last)
    }

    /// The same if it may be one of them.
    pub fn is_between_or_equal_to(&self, a: &Self, b: &Self) -> bool { self.date == a.date || self.date == b.date || self.is_between(a, b) }

    /// Whether all derivatives are zero.
    pub fn has_zero_field(&self) -> bool { self.shift.addendum().is_zero() }

    /// What a clock in the scale shows. Dates at infinity have the first and the last day there is.
    pub fn reading(&self, scale: Scale) -> DateTime { self.date.reading(scale) }

    /// The Julian date in a scale, with fractions.
    pub fn julian_date(&self, scale: Scale) -> T { self.shift / JULIAN_DAY + self.date.julian_date(scale) }

    pub fn modified_julian_date(&self, scale: Scale) -> T { self.shift / JULIAN_DAY + (self.date.julian_date(scale) - JULIAN_TO_MODIFIED) }

    /// Days since the noon before the year in this scale, so 1.5 at noon of its first day. Infinite at infinity, also in the past, where Orekit throws an exception.
    pub fn day_of_year(&self, scale: Scale) -> T {
        if !self.date.is_finite() { return self.since_epoch(Epoch::J2000) / JULIAN_DAY; }
        let year = self.reading(scale).date.year;
        let noon = DateTime { date: Date { year: year - 1, month: 12, day: 31 }, hour: 12, minute: 0, second: TimeOffset::ZERO };
        self.since_epoch(scale.to_epoch(&noon)) / JULIAN_DAY
    }
}

/// The order of dates, in which what is not a date comes after all others.
fn compare(a: Epoch, b: Epoch) -> Ordering { a.0.is_nan().cmp(&b.0.is_nan()).then(a.cmp(&b)) }

impl Epoch {
    /// From a day counted from the one that begins on -4712-01-01T12:00:00 and the seconds since its noon, in a scale whose own offset needs the date: it is found by the offset of both scales at the same reading of `pivot`.
    pub fn from_julian_date_by(day: i32, since_noon: f64, scale: Scale, pivot: Scale) -> Self {
        let date = FieldEpoch::from_julian_date(day, since_noon, pivot).date;
        date.shifted_exact(pivot.offset_from_tai(date) - scale.offset_from_tai(date))
    }

    /// From a year with fractions that counts Besselian years from B1900.0. The last bits differ from those of [`FieldEpoch::from_besselian_epoch`], as in Orekit.
    pub fn from_besselian_epoch(year: f64) -> Self { Self::J2000.shifted(linear_combination([BESSELIAN_YEAR, JULIAN_DAY, JULIAN_DAY], [year - 1900.0, -36525.0, 0.31352])) }

    /// The difference of what a clock in the scale shows at both dates.
    pub fn apparently_since(self, other: Self, scale: Scale) -> TimeOffset {
        self.0 + scale.offset_from_tai(self) + (-other.0) + (-scale.offset_from_tai(other))
    }

    /// The Julian date in a scale, with fractions.
    pub fn julian_date(self, scale: Scale) -> f64 {
        let origin = scale.to_epoch(&DateTime { date: JULIAN_ORIGIN, hour: 12, minute: 0, second: TimeOffset::ZERO });
        self.apparently_since(origin, scale).to_f64() / JULIAN_DAY
    }

    /// What a clock in the scale shows, also at infinity.
    pub fn reading(self, scale: Scale) -> DateTime {
        if self.is_finite() { return scale.to_date_time(self); }
        let zero = |date| DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO };
        if self.0.is_nan() { DateTime { second: TimeOffset::NAN, ..zero(Date { year: 2000, month: 1, day: 1 }) } }
        else if self.0 == TimeOffset::NEG_INFINITY { zero(Date::from_j2000_day(i32::MIN)) }
        else { DateTime { date: Date::from_j2000_day(i32::MAX), hour: 23, minute: 59, second: TimeOffset { seconds: 59, attos: 999_000_000_000_000_000 } } }
    }
}

impl DateTime {
    /// The reading of a clock without leap seconds after some time. None if the day is not clear, because the time in seconds rounds up to its end.
    pub fn later(self, offset: TimeOffset) -> Option<Self> {
        let time = TimeOffset { seconds: i64::from(3600 * self.hour + 60 * self.minute), attos: 0 } + self.second + offset;
        let days = (time.to_f64() / JULIAN_DAY).floor() as i32;
        let time = time - TimeOffset { seconds: i64::from(days) * 86400, attos: 0 };
        if !time.is_finite() || !(0..86400).contains(&time.seconds) { return None; }
        let date = Date::from_j2000_day(self.date.j2000_day().wrapping_add(days));
        Some(Self::from_day_time(date, time, TimeOffset::ZERO, 60))
    }

    /// Seconds since midnight in UTC, for the reading of a clock that is some minutes ahead of it.
    pub fn seconds_in_utc_day(&self, from_utc: i32) -> f64 { self.utc_time(from_utc).to_f64() }

    pub(super) fn utc_time(&self, from_utc: i32) -> TimeOffset {
        TimeOffset { seconds: 60 * (i64::from(self.minute) - i64::from(from_utc)) + 3600 * i64::from(self.hour), attos: 0 } + self.second
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn derivatives_follow_the_date() {
        let start = FieldEpoch::after(Epoch::J2000, Gradient::<2>::variable(0, 10.0));
        let end = start.shifted_by(Gradient::variable(1, 5.0) * 2.0).shifted(1.0);
        let elapsed = end.since_epoch(Epoch::J2000);
        assert_eq!((elapsed.v, elapsed.d), (21.0, [1.0, 2.0]));
        assert_eq!(end.since(&start).d, [0.0, 2.0]);
        assert_eq!(FieldEpoch::median(&start, &end).since(&start).d, [0.0, 1.0]);
        assert!(!end.has_zero_field() && FieldEpoch::<Gradient<2>>::from(end.date).has_zero_field());
        // the same date with other derivatives
        assert!(end != FieldEpoch::from(end.date) && end.compare(&end.date.into()).is_eq());
        assert_eq!(start.accelerating().since_epoch(Epoch::J2000).d.v, 1.0);
    }

    #[test]
    fn dates_that_are_none_come_last() {
        type Date = FieldEpoch<f64>;
        let not_a_date = Date::from(Epoch(TimeOffset::NAN));
        assert!(not_a_date.is_after(&Date::FUTURE_INFINITY) && Date::PAST_INFINITY.is_before(&Date::from(Epoch::J2000)));
        assert!(Date::from(Epoch::J2000).is_between(&not_a_date, &Date::PAST_INFINITY));
    }
}
