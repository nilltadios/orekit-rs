use crate::time::{Date, Epoch, Scale, TimeOffset};

/// How a constellation counts weeks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Calendar { Gps, Galileo, Beidou, /** Only for dates in headers: messages count like GPS. */ Navic }

impl Calendar {
    fn scale(self) -> Scale<'static> { match self { Self::Beidou => Scale::Beidou, _ => Scale::Gps } }

    /// First day of week 0, in days since 2000-01-01.
    fn origin(self) -> i32 {
        match self {
            Self::Gps => Date { year: 1980, month: 1, day: 6 }, Self::Galileo | Self::Navic => Date { year: 1999, month: 8, day: 22 }, Self::Beidou => Date { year: 2006, month: 1, day: 1 },
        }.j2000_day()
    }

    /// Weeks after which the broadcast number starts again from 0.
    fn cycle(self) -> i32 { match self { Self::Gps | Self::Navic => 1024, Self::Galileo => 4096, Self::Beidou => 8192 } }

    /// An instant given as a day since 2000-01-01 and a time in that day.
    fn epoch(self, day: i64, time: TimeOffset) -> Epoch {
        Epoch(TimeOffset::new(day * 86400 - 43200, 0) + time - self.scale().offset_from_tai(Epoch::J2000_TAI))
    }
}

/// A date given as week number and seconds in the week.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GnssDate { pub week: i64, pub seconds: f64, pub date: Epoch }

impl GnssDate {
    /// Not a date: the message does not have it. A date that is there but blank has its week number.
    pub const NONE: Self = Self { week: i64::MIN, seconds: f64::NAN, date: Epoch(TimeOffset::NAN) };

    /// Week numbers below one cycle are taken as broadcast ones, and moved by whole cycles until the date is at most half a cycle
    /// before `reference` (days since 2000-01-01), even if they were meant literally. `None` for absurd numbers, or if a reference
    /// is needed and missing. Moving dates that were meant literally is finding F35.
    pub fn new(week: i32, seconds: f64, calendar: Calendar, reference: Option<i32>) -> Option<Self> {
        let time = TimeOffset::from_f64(seconds);
        if week.unsigned_abs() > 1_000_000 || time.seconds.unsigned_abs() > 1_000_000_000_000 { return None; }
        // what is left after rounding to attoseconds, without the sign of zero
        let seconds = time.to_f64();
        // a missing time (NaN) becomes the last instant of the day before, as in Java
        let time = TimeOffset::new(time.seconds, time.attos);
        let mut day = calendar.origin() as i64 + 7 * week as i64 + time.seconds.div_euclid(86400);
        let in_day = TimeOffset { seconds: time.seconds.rem_euclid(86400), attos: time.attos };
        let (mut week, cycle) = (week as i64, calendar.cycle() as i64);
        if week < cycle {
            let oldest = reference? as i64 - 7 * cycle / 2;
            while day < oldest { day += 7 * cycle; week += cycle; }
        }
        Some(Self { week, seconds, date: calendar.epoch(day, in_day) })
    }

    /// Week and seconds of an instant, without any change of cycle.
    pub fn from_epoch(date: Epoch, calendar: Calendar) -> Self {
        let start = calendar.epoch(calendar.origin() as i64, TimeOffset::ZERO);
        let week = (date.since(start) / 604800.0).floor();
        Self { week: week as i64, seconds: date.since(start.shifted(604800.0 * week)), date }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn absurd_weeks_and_seconds() {
        let date = |week, seconds| GnssDate::new(week, seconds, Calendar::Gps, Some(0)).is_some();
        assert_eq!([date(2000, 5.0), date(1_000_001, 5.0), date(-1_000_001, 5.0), date(2000, 2e12), date(2000, -2e12)], [true, false, false, false, false]);
    }
}
