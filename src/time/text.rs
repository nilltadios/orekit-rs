//! Dates and readings of clocks as text, names of months, and the dates of Java and Unix.
use super::calendar::not_in_day;
use super::{Date, DateTime, Epoch, Scale, TimeOffset, Unit, JULIAN_DAY};
use crate::errors::{Error, Orekit};
use std::fmt;

const ATTOS: i64 = 1_000_000_000_000_000_000;
/// Days from 1970-01-01 to 2000-01-01.
const UNIX_TO_2000: i64 = 10957;
const MONTHS: [&str; 12] = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"];

/// The English name of a month from 1 to 12; its first three letters are the usual abbreviation.
pub fn month_name(month: i32) -> Option<&'static str> { MONTHS.get(usize::try_from(month).ok()?.checked_sub(1)?).copied() }

/// The number of a month from its name, its abbreviation or its number, in any case and with blanks around it.
pub fn parse_month(text: &str) -> Result<i32, Error> {
    let all = text;
    let text = text.trim_matches(|c| c <= ' ');
    let named = MONTHS.iter().position(|m| m.eq_ignore_ascii_case(text) || m[..3].eq_ignore_ascii_case(text)).map(|i| i as i32 + 1);
    if let Some(month) = named { return Ok(month); }
    let number = text.parse::<i32>().map_err(|_| Error::new(Orekit::UnknownMonth, [all.into()]))?;
    if (1..=12).contains(&number) { Ok(number) } else { Err(Error::new(Orekit::UnknownMonth, [number.into()])) }
}

impl fmt::Display for Date {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result { write!(f, "{:04}-{:02}-{:02}", self.year, self.month, self.day) }
}

/// How far a clock is ahead of UTC, such as `+01:30`.
pub fn zone_text(from_utc: i32) -> String { format!("{}{:02}:{:02}", if from_utc < 0 { '-' } else { '+' }, from_utc.abs() / 60, from_utc.abs() % 60) }

/// Days, hours, minutes and seconds, without those before the seconds that are zero.
pub fn duration_text(seconds: f64) -> Result<String, Error> {
    let all = seconds.abs();
    let rest = TimeOffset::from_f64(all % JULIAN_DAY);
    if !rest.is_finite() { return Err(not_in_day(rest)); }
    let second = TimeOffset { seconds: rest.seconds % 60, attos: rest.attos }.to_f64();
    let second = if second != 0.0 && second < 1e-3 { let t = format!("{second:E}"); if t.contains('.') { t } else { t.replace('E', ".0E") } } else { format!("{second:?}") };
    let part = |n: i64, unit: &str| if n == 0 { String::new() } else { format!("{n} {unit} ") };
    let days = part((all / JULIAN_DAY) as i32 as i64, "d") + &part(rest.seconds / 3600, "h") + &part(rest.seconds % 3600 / 60, "min");
    Ok(format!("{}{days}{second} s", if seconds < 0.0 { "-" } else { "" }))
}

impl DateTime {
    /// As in ISO 8601, with as many decimals as it takes, but at least three.
    pub fn text(&self) -> String {
        if self.second.is_nan() { return format!("{}T{:02}:{:02}:NaN", self.date, self.hour, self.minute); }
        let decimals = format!("{:018}", self.second.attos);
        format!("{}T{:02}:{:02}:{:02}.{}", self.date, self.hour, self.minute, self.second.seconds, &decimals[..decimals.trim_end_matches('0').len().max(3)])
    }

    /// The same with a fixed number of decimals, which may move the time to the next minute or day. As in Orekit, one that is not a number becomes the next minute.
    pub fn rounded_text(self, minute_duration: i64, decimals: u32) -> String {
        let t = self.rounded_up(minute_duration, decimals);
        let unit = 10_i64.pow(18 - decimals.min(18));
        let second = TimeOffset::new(t.second.seconds, (t.second.attos + unit / 2) / unit * unit);
        let text = format!("{}T{:02}:{:02}:{:02}", t.date, t.hour, t.minute, second.seconds);
        if decimals == 0 { text } else { format!("{text}.{:0width$}", second.attos / unit, width = decimals.min(18) as usize) }
    }

    /// As in RFC 3339, with as many decimals as it takes, for the reading of a clock that is some minutes ahead of UTC.
    pub fn rfc3339(&self, from_utc: i32) -> String {
        if self.second.is_nan() { return self.text() + &if from_utc == 0 { "Z".into() } else { zone_text(from_utc) }; }
        let decimals = format!(".{:018}", self.second.attos);
        let zone = if from_utc == 0 { "Z".into() } else { zone_text(from_utc) };
        format!("{}T{:02}:{:02}:{:02}{}{zone}", self.date, self.hour, self.minute, self.second.seconds, decimals.trim_end_matches('0').trim_end_matches('.'))
    }

    /// The reading a number of units later. As in Orekit, whole days before the first moment of a day give the end of the day before. An error for one that is not a number.
    pub fn later_by(self, count: i64, unit: Unit) -> Result<Self, Error> {
        if !self.second.is_finite() { return Err(not_in_day(self.second)); }
        let time = self.utc_time(0) + TimeOffset::of(count, unit);
        let days = time.seconds / 86400 - i64::from(time.seconds < 0);
        let rest = TimeOffset { seconds: time.seconds - 86400 * days, attos: time.attos };
        let date = Date::from_j2000_day(self.date.j2000_day().wrapping_add(days as i32));
        if rest.seconds < 86400 { return Ok(Self::from_day_time(date, rest, TimeOffset::ZERO, 60)); }
        Ok(Self { date, hour: 23, minute: 59, second: TimeOffset { seconds: rest.seconds - 86340, attos: rest.attos } })
    }

    /// Seconds since the reading of another clock; both are so many minutes ahead of UTC.
    pub fn since(&self, from_utc: i32, other: &Self, other_from_utc: i32) -> f64 {
        JULIAN_DAY * f64::from(self.date.j2000_day() - other.date.j2000_day()) + (self.utc_time(from_utc) - other.utc_time(other_from_utc)).to_f64()
    }

    /// The same in whole units, where days and the time of the day are rounded apart from each other.
    pub fn since_in(&self, from_utc: i32, other: &Self, other_from_utc: i32, unit: Unit) -> i64 {
        TimeOffset::DAY.rounded(unit) * i64::from(self.date.j2000_day() - other.date.j2000_day()) + (self.utc_time(from_utc) - other.utc_time(other_from_utc)).rounded(unit)
    }
}

impl Epoch {
    /// From the time since 1970-01-01T00:00:00 of a clock that has no leap seconds. As in Orekit, an error before that unless it is midnight, here that for a
    /// `Date` of Java: an `Instant` has another one.
    pub fn from_unix(time: TimeOffset, scale: Scale) -> Result<Self, Error> {
        let (whole, fraction) = if time.seconds < 0 && time.attos > 0 { (time.seconds + 1, time.attos - ATTOS) } else { (time.seconds, time.attos) };
        if whole % 86400 < 0 || fraction < 0 { return Err(not_in_day(TimeOffset::new(whole % 86400, fraction))); }
        let date = Date::from_j2000_day((whole / 86400 - UNIX_TO_2000) as i32);
        Ok(scale.to_epoch(&DateTime::from_day_time(date, TimeOffset { seconds: whole % 86400, attos: fraction }, TimeOffset::ZERO, 60)))
    }

    /// Milliseconds since 1970-01-01T00:00:00 as a clock of the scale shows them, without leap seconds. Rounding comes after the time in seconds as one number.
    pub fn unix_milliseconds(self, scale: Scale) -> i64 {
        let x = ((self.0 + scale.offset_from_tai(self)).to_f64() + (UNIX_TO_2000 as f64 + 0.5) * JULIAN_DAY) * 1000.0;
        x.floor() as i64 + i64::from(x - x.floor() >= 0.5)
    }

    /// Seconds and nanoseconds since 1970-01-01T00:00:00 as a clock of the scale shows them; an error in a leap second, after the year 9999 and from -999 to -1. As in Orekit, days before 1582-10-15 are taken as days
    /// of the Gregorian calendar with the same name, and those that it has not give an error.
    pub fn unix_nanoseconds(self, scale: Scale) -> Result<(i64, i64), Error> {
        let t = self.reading(scale).rounded_up(scale.minute_duration(self), 9);
        let nanos = (t.second.attos + 500_000_000) / 1_000_000_000;
        let second = t.second.seconds + nanos / 1_000_000_000;
        let day = t.date.gregorian_day().filter(|_| second < 60 && t.date.year < 10000 && !(-999..0).contains(&t.date.year));
        let day = i64::from(day.ok_or_else(|| Error::unchecked("a date that has no instant in Java"))?);
        Ok(((day + UNIX_TO_2000) * 86400 + i64::from(3600 * t.hour + 60 * t.minute) + second, nanos % 1_000_000_000))
    }

    /// What a clock that is some minutes ahead of a scale shows. A leap second has its place in the shifted minute.
    pub fn reading_ahead(self, scale: Scale, from_utc: i32) -> DateTime {
        let t = self.reading(scale);
        let minutes = 60 * t.hour + t.minute + from_utc;
        let date = Date::from_j2000_day(t.date.j2000_day().wrapping_add(minutes.div_euclid(1440)));
        DateTime { date, hour: minutes.rem_euclid(1440) / 60, minute: minutes.rem_euclid(60), second: t.second }
    }

    /// The text of a date in UTC as Orekit's `toString`.
    pub fn utc_text(self, utc: &super::Utc) -> String { self.reading(Scale::Utc(utc)).text() + "Z" }
}

/// The time between two dates, both included.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval { pub start: Epoch, pub end: Epoch }

impl Interval {
    pub const ALWAYS: Self = Self { start: Epoch::PAST_INFINITY, end: Epoch::FUTURE_INFINITY };
    /// The dates may be in any order.
    pub fn new(a: Epoch, b: Epoch) -> Self { if b.chronological() < a.chronological() { Self { start: b, end: a } } else { Self { start: a, end: b } } }
    pub fn duration(&self) -> f64 { self.end.since(self.start) }
    pub fn contains(&self, date: Epoch) -> bool { self.start.chronological() <= date.chronological() && self.end.chronological() >= date.chronological() }
    pub fn covers(&self, other: &Self) -> bool { self.contains(other.start) && self.contains(other.end) }
    pub fn meets(&self, other: &Self) -> bool { self.end.chronological() >= other.start.chronological() && self.start.chronological() <= other.end.chronological() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn texts() {
        let t = DateTime::new(2003, 12, 31, 23, 59, 59.96).unwrap();
        assert_eq!((t.text().as_str(), t.rounded_text(60, 1).as_str(), t.rounded_text(61, 1).as_str()), ("2003-12-31T23:59:59.960000000000000856", "2004-01-01T00:00:00.0", "2003-12-31T23:59:60.0"));
        assert_eq!(DateTime::new(2003, 1, 1, 0, 0, 0.5).unwrap().rfc3339(-90), "2003-01-01T00:00:00.5-01:30");
        assert_eq!(duration_text(-90061.0).unwrap(), "-1 d 1 h 1 min 1.0 s");
        assert_eq!([" aug ", "September", "11", "0", "x"].map(|m| parse_month(m).ok()), [Some(8), Some(9), Some(11), None, None]);
    }
}
