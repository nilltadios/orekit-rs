use super::TimeOffset;

/// Calendar date: proleptic Julian before year 1, Julian to 1582-10-04, Gregorian from 1582-10-15.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Date { pub year: i32, pub month: i32, pub day: i32 }

const MJD_TO_J2000: i32 = 51544;
/// The years of the first and the last day that 32 bits can count.
const YEARS: [i32; 2] = [-5877490, 5881610];
const MONTH_END: [i32; 13] = [0, 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334];

#[derive(Clone, Copy, PartialEq)]
enum Era { ProlepticJulian, Julian, Gregorian }

impl Era {
    fn leap(self, y: i32) -> bool {
        y % 4 == 0 && (self != Era::Gregorian || y % 400 == 0 || y % 100 != 0)
    }
    /// Day number (from 2000-01-01) of December 31 of year `y`. At the ends of 32 bits it begins again from the other end, as in Java.
    fn last_day(self, y: i32) -> i32 {
        let y = i64::from(y);
        (match self {
            Era::ProlepticJulian => 365 * y + (y + 1) / 4 - 730123,
            Era::Julian => 365 * y + y / 4 - 730122,
            Era::Gregorian => 365 * y + y / 4 - y / 100 + y / 400 - 730120,
        }) as i32
    }
}

impl Date {
    /// Validates the date against the calendar in force at that time.
    pub fn new(year: i32, month: i32, day: i32) -> Option<Self> {
        if !(1..=12).contains(&month) || !(1..=31).contains(&day) { return None; }
        let d = Self { year, month, day };
        (Self::from_j2000_day(d.j2000_day()) == d).then_some(d)
    }

    pub fn from_mjd(mjd: i32) -> Self { Self::from_j2000_day(mjd.wrapping_sub(MJD_TO_J2000)) }

    /// From the number of days since 2000-01-01.
    pub fn from_j2000_day(n: i32) -> Self {
        let l = n as i64;
        let (era, year) = if n >= -152384 {
            let y = ((400 * l + 292194288) / 146097) as i32;
            (Era::Gregorian, if n <= Era::Gregorian.last_day(y - 1) { y - 1 } else { y })
        } else if n > -730122 {
            (Era::Julian, ((4 * l + 2921948) / 1461) as i32)
        } else {
            (Era::ProlepticJulian, -((-4 * l - 2920488) / 1461) as i32)
        };
        let in_year = n.wrapping_sub(era.last_day(year - 1));
        let leap = era.leap(year) as i32;
        let month = if in_year < 32 { 1 } else { (10 * in_year + 323 - 10 * leap) / 306 };
        Self { year, month, day: in_year - Self::before_month(month, leap) }
    }

    fn before_month(month: i32, leap: i32) -> i32 { MONTH_END[month as usize] + if month > 2 { leap } else { 0 } }

    pub fn j2000_day(self) -> i32 {
        let Self { year, month, day } = self;
        let era = if year < 1 { Era::ProlepticJulian }
            else if (year, month, day) < (1582, 10, 5) { Era::Julian } else { Era::Gregorian };
        era.last_day(year.wrapping_sub(1)).wrapping_add(Self::before_month(month, era.leap(year) as i32) + day)
    }

    /// The same if this were a date of the Gregorian calendar, also before that began; None if there is no such day in it.
    pub(super) fn gregorian_day(self) -> Option<i32> {
        // four centuries repeat
        let cycles = (self.year - 2000).div_euclid(400);
        let year = self.year - 400 * cycles;
        let leap = Era::Gregorian.leap(year) as i32;
        let end = if self.month == 12 { 365 + leap } else { Self::before_month(self.month + 1, leap) };
        let day = Self::before_month(self.month, leap) + self.day;
        (day <= end).then(|| Era::Gregorian.last_day(year - 1) + day + 146097 * cycles)
    }

    pub fn mjd(self) -> i32 { self.j2000_day().wrapping_add(MJD_TO_J2000) }

    /// From the number of a day in its year, which begins with 1.
    pub fn from_day_of_year(year: i32, day: i32) -> Option<Self> {
        let date = Self::from_j2000_day(Self::year_end(year.wrapping_sub(1))?.checked_add(day)?);
        (day > 0 && date.year == year).then_some(date)
    }

    /// The number of the day in its year, which begins with 1. None in the first year that days can be counted in, whose beginning has no number.
    pub fn day_of_year(self) -> Option<i32> { Some(self.j2000_day().wrapping_sub(Self::year_end(self.year.wrapping_sub(1))?)) }

    fn year_end(year: i32) -> Option<i32> { (YEARS[0]..YEARS[1]).contains(&year).then(|| Self { year, month: 12, day: 31 }.j2000_day()) }

    /// Monday of the first week of a year, which is the week with its first Thursday.
    fn first_monday(year: i32) -> Option<i32> {
        if year <= YEARS[0] || year > YEARS[1] { return None; }
        let first = Self { year, month: 1, day: 1 }.j2000_day();
        let offset = 4 - first.wrapping_add(2) % 7;
        Some(first + offset - if offset > 3 { 7 } else { 0 })
    }

    /// From a week and a day in it, which begins with 1 for Monday.
    pub fn from_week(year: i32, week: i32, day: i32) -> Option<Self> {
        let date = Self::from_j2000_day(Self::first_monday(year)?.wrapping_add(week.wrapping_mul(7).wrapping_add(day).wrapping_sub(8)));
        (date.week() == Some(week) && day == date.day_of_week()).then_some(date)
    }

    /// The number of the week, which may belong to the year before or after. None where one of these years has no beginning that can be counted.
    pub fn week(self) -> Option<i32> {
        let (day, monday) = (self.j2000_day(), Self::first_monday(self.year)?);
        let mut days = day - monday;
        if days < 0 {
            days = day - Self::first_monday(self.year - 1)?;
        } else if days > 363 {
            let length = Self::first_monday(self.year + 1)? - monday;
            if days >= length { days -= length; }
        }
        Some(1 + days / 7)
    }

    /// From 1 for Monday to 7 for Sunday.
    pub fn day_of_week(self) -> i32 { match self.j2000_day().wrapping_add(6) % 7 { d if d < 1 => d + 7, d => d } }
}

/// Calendar date and time of day; `second` can reach 60.x during a leap second.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DateTime { pub date: Date, pub hour: i32, pub minute: i32, pub second: TimeOffset }

impl DateTime {
    pub fn new(year: i32, month: i32, day: i32, hour: i32, minute: i32, second: f64) -> Option<Self> {
        let second = TimeOffset::from_f64(second);
        let valid = (0..24).contains(&hour) && (0..60).contains(&minute)
            && second.is_finite() && (0..62).contains(&second.seconds);
        valid.then_some(Self { date: Date::new(year, month, day)?, hour, minute, second })
    }

    /// This time, or the next full minute if the seconds would be rounded up to it when they are given with so many decimals.
    pub fn rounded_up(self, minute_duration: i64, decimals: u32) -> Self {
        let limit = TimeOffset { seconds: minute_duration - 1, attos: 1_000_000_000_000_000_000 - 5 * 10_i64.pow(17 - decimals.min(17)) };
        if !self.second.is_nan() && self.second < limit { return self; }
        let minutes = 60 * self.hour + self.minute + 1;
        Self { date: Date::from_j2000_day(self.date.j2000_day().wrapping_add(minutes / 1440)), hour: minutes / 60 % 24, minute: minutes % 60, second: TimeOffset::ZERO }
    }

    pub fn seconds_in_day(&self) -> f64 { (self.second + TimeOffset::new((3600 * self.hour + 60 * self.minute) as i64, 0)).to_f64() }

    /// Splits a time of day; `leap` is non-zero only inside a leap second.
    pub(super) fn from_day_time(date: Date, in_day: TimeOffset, leap: TimeOffset, minute_duration: i64) -> Self {
        let s = in_day.seconds;
        let mut second = TimeOffset::new(s % 60, in_day.attos) + leap;
        if second.seconds >= minute_duration {
            second = TimeOffset { seconds: minute_duration - 1, attos: 999_999_999_999_999_999 };
        }
        Self { date, hour: (s / 3600) as i32, minute: (s % 3600 / 60) as i32, second }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first days of the Julian calendar without a date before our era, as `DateComponents` has them: `tools/unit-values.sh`.
    #[test]
    fn where_calendars_change() {
        let days = [-730123, -730122, -730121, -730120].map(|n| { let Date { year, month, day } = Date::from_j2000_day(n); (year, month, day) });
        assert_eq!(days, [(0, 12, 30), (0, 12, 31), (1, 1, 1), (1, 1, 2)]);
    }

    #[test]
    fn last_day_of_week() {
        assert_eq!(Date::from_j2000_day(i32::MAX).day_of_week(), 3);
    }

    /// A reading never has more seconds than its minute.
    #[test]
    fn the_last_second_of_a_minute() {
        let date = Date { year: 2019, month: 5, day: 6 };
        let second = |leap: i64, minute: i64| DateTime::from_day_time(date, TimeOffset { seconds: 3659, attos: 5 }, TimeOffset { seconds: leap, attos: 0 }, minute).second;
        assert_eq!([second(0, 60), second(1, 61)], [TimeOffset { seconds: 59, attos: 5 }, TimeOffset { seconds: 60, attos: 5 }]);
        assert_eq!(second(1, 60), TimeOffset { seconds: 59, attos: 999_999_999_999_999_999 });
    }
}
