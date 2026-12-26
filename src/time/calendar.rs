use super::TimeOffset;

/// Calendar date: proleptic Julian before year 1, Julian to 1582-10-04, Gregorian from 1582-10-15.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Date { pub year: i32, pub month: i32, pub day: i32 }

const MJD_TO_J2000: i32 = 51544;
const MONTH_END: [i32; 13] = [0, 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334];

#[derive(Clone, Copy, PartialEq)]
enum Era { ProlepticJulian, Julian, Gregorian }

impl Era {
    fn leap(self, y: i32) -> bool {
        y % 4 == 0 && (self != Era::Gregorian || y % 400 == 0 || y % 100 != 0)
    }
    /// Day number (from 2000-01-01) of December 31 of year `y`.
    fn last_day(self, y: i32) -> i32 {
        match self {
            Era::ProlepticJulian => 365 * y + (y + 1) / 4 - 730123,
            Era::Julian => 365 * y + y / 4 - 730122,
            Era::Gregorian => 365 * y + y / 4 - y / 100 + y / 400 - 730120,
        }
    }
}

impl Date {
    /// Validates the date against the calendar in force at that time.
    pub fn new(year: i32, month: i32, day: i32) -> Option<Self> {
        if !(1..=12).contains(&month) || !(1..=31).contains(&day) { return None; }
        let d = Self { year, month, day };
        (Self::from_j2000_day(d.j2000_day()) == d).then_some(d)
    }

    pub fn from_mjd(mjd: i32) -> Self { Self::from_j2000_day(mjd - MJD_TO_J2000) }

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
        let in_year = n - era.last_day(year - 1);
        let leap = era.leap(year) as i32;
        let month = if in_year < 32 { 1 } else { (10 * in_year + 323 - 10 * leap) / 306 };
        Self { year, month, day: in_year - Self::before_month(month, leap) }
    }

    fn before_month(month: i32, leap: i32) -> i32 { MONTH_END[month as usize] + if month > 2 { leap } else { 0 } }

    pub fn j2000_day(self) -> i32 {
        let Self { year, month, day } = self;
        let era = if year < 1 { Era::ProlepticJulian }
            else if (year, month, day) < (1582, 10, 5) { Era::Julian } else { Era::Gregorian };
        era.last_day(year - 1) + Self::before_month(month, era.leap(year) as i32) + day
    }

    pub fn mjd(self) -> i32 { MJD_TO_J2000 + self.j2000_day() }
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
        if self.second < limit { return self; }
        let minutes = 60 * self.hour + self.minute + 1;
        Self { date: Date::from_j2000_day(self.date.j2000_day() + minutes / 1440), hour: minutes / 60 % 24, minute: minutes % 60, second: TimeOffset::ZERO }
    }

    /// As in ISO 8601, with as many decimals as it takes, but at least three.
    pub fn text(&self) -> String {
        let Date { year, month, day } = self.date;
        let decimals = format!("{:018}", self.second.attos);
        let decimals = &decimals[..decimals.trim_end_matches('0').len().max(3)];
        format!("{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}.{decimals}", self.hour, self.minute, self.second.seconds)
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
