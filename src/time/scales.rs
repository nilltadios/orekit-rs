use super::{ClockScale, Date, DateTime, Epoch, SatelliteClock, TimeOffset, JULIAN_CENTURY, JULIAN_DAY};
use crate::math::fast;

const TT_MINUS_TAI: TimeOffset = TimeOffset { seconds: 32, attos: 184_000_000_000_000_000 };
const GLONASS_MINUS_UTC: TimeOffset = TimeOffset { seconds: 10800, attos: 0 };
const NANOS: i64 = 1_000_000_000;
/// 1977-01-01T00:00:00 TAI, origin of TCG and TCB.
pub(super) const ORIGIN: Epoch = Epoch(TimeOffset { seconds: (43144 - 51544) * 86400 - 43200, attos: 0 });

/// One segment of the UTC-TAI history.
#[derive(Clone, Copy, Debug)]
pub struct Leap {
    /// Start of the leap and of the validity of the new offset.
    pub date: Epoch,
    pub validity_start: Epoch,
    pub mjd: i32,
    pub leap: TimeOffset,
    offset: TimeOffset,
    mjd_ref: i32,
    reference: Epoch,
    /// Drift in nanoseconds per UTC second (only before 1972).
    slope: i64,
}

impl Leap {
    /// TAI-UTC at an instant.
    fn at(&self, date: Epoch) -> TimeOffset {
        if self.slope == 0 { return self.offset; }
        // signed durations: Java multiplies magnitudes, then restores the sign
        let delta = date.since_exact(self.reference);
        self.offset + delta.mul(self.slope).div(self.slope + NANOS)
    }

    /// TAI-UTC at a UTC day and offset within that day.
    fn at_utc(&self, mjd: i32, in_day: TimeOffset) -> TimeOffset {
        if self.slope == 0 { return self.offset; }
        let delta = TimeOffset::new((mjd - self.mjd_ref) as i64 * 86400 + in_day.seconds, in_day.attos);
        self.offset + delta.mul(self.slope).div(NANOS)
    }
}

/// The UTC scale with its full history, including the 1961-1971 drift periods.
#[derive(Clone, Debug)]
pub struct Utc { leaps: Vec<Leap> }

/// (start, reference MJD, TAI-UTC at the reference, drift in ns/s)
pub(super) type Model = (Date, i32, TimeOffset, i64);

/// Year and month of a change, reference day, TAI-UTC there in microseconds, and drift.
#[rustfmt::skip]
const DRIFT: [(i32, i32, i32, i64, i64); 13] = [
    (1961, 1, 37300, 1_422_818, 15), (1961, 8, 37300, 1_372_818, 15), (1962, 1, 37665, 1_845_858, 13), (1963, 11, 37665, 1_945_858, 13),
    (1964, 1, 38761, 3_240_130, 15), (1964, 4, 38761, 3_340_130, 15), (1964, 9, 38761, 3_440_130, 15), (1965, 1, 38761, 3_540_130, 15),
    (1965, 3, 38761, 3_640_130, 15), (1965, 7, 38761, 3_740_130, 15), (1965, 9, 38761, 3_840_130, 15), (1966, 1, 39126, 4_313_170, 30),
    (1968, 2, 39126, 4_213_170, 30),
];

impl Utc {
    /// Parses a USNO `tai-utc.dat` file.
    pub fn parse_tai_utc_dat(text: &str) -> Result<Self, String> {
        const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];
        let mut models: Vec<Model> = Vec::new();
        for (n, line) in text.lines().enumerate() {
            let parse = || -> Option<Model> {
                let (date, rest) = line.split_once("=JD")?;
                let mut f = date.split_whitespace();
                let year = f.next()?.parse().ok()?;
                let month = f.next()?;
                let month = MONTHS.iter().position(|m| *m == month)? as i32 + 1;
                let date = Date::new(year, month, f.next()?.parse().ok()?)?;
                let (day, rest) = rest.split_once("TAI-UTC=")?;
                if day.trim().parse::<f64>().ok()?.ceil() as i32 - 2_400_001 != date.mjd() { return None; }
                let offset = TimeOffset::parse(rest.split_whitespace().next()?)?;
                let (_, rest) = rest.split_once("(MJD")?;
                let (mjd, rest) = rest.split_once(')')?;
                let mjd: f64 = mjd.split_once('-')?.1.trim().parse().ok()?;
                let slope = rest.split_once('X')?.1.trim().trim_end_matches('S');
                Some((date, fast::rint(mjd) as i32, offset, TimeOffset::parse(slope)?.attos / (86400 * NANOS)))
            };
            if line.trim().is_empty() { continue; }
            let m = parse().ok_or_else(|| format!("tai-utc.dat line {}: cannot parse {line:?}", n + 1))?;
            if models.last().is_some_and(|p| p.0 >= m.0) {
                return Err(format!("tai-utc.dat line {}: dates are not increasing", n + 1));
            }
            models.push(m);
        }
        if models.is_empty() { return Err("tai-utc.dat has no entries".into()); }
        Self::from_models(&models)
    }

    /// Builds the history from its parts in order. The drift until 1972 is added if they begin later.
    pub(super) fn from_models(models: &[Model]) -> Result<Self, String> {
        let mut leaps: Vec<Leap> = Vec::with_capacity(models.len());
        let drift = DRIFT.iter().map(|&(year, month, mjd_ref, millionths, slope)| {
            (Date { year, month, day: 1 }, mjd_ref, TimeOffset::new(0, millionths * 1_000_000_000_000), slope)
        });
        for (date, mjd_ref, offset, slope) in drift.filter(|_| models[0].0.year > 1968).chain(models.iter().copied()) {
            let mjd = date.mjd();
            let midnight = tai_midnight(mjd);
            let before = leaps.last().map_or(TimeOffset::ZERO, |p| p.at_utc(mjd, TimeOffset::ZERO));
            let start = midnight.shifted_exact(before);
            let dt = (mjd - mjd_ref) as i64 * 86400;
            let drift = TimeOffset { seconds: 0, attos: NANOS }.mul(slope * dt.abs());
            let after = if dt < 0 { offset - drift } else { offset + drift };
            let leap = midnight.shifted_exact(after).since_exact(start).mul(NANOS).div(NANOS + slope);
            leaps.push(Leap { date: start, validity_start: start.shifted_exact(leap), mjd, leap, offset, mjd_ref, slope,
                reference: tai_midnight(mjd_ref).shifted_exact(offset) });
        }
        if leaps.is_sorted_by(|a, b| a.date < b.date) { Ok(Self { leaps }) } else { Err("the leap seconds are not in order".into()) }
    }

    pub fn leaps(&self) -> &[Leap] { &self.leaps }

    #[inline]
    /// Orekit applies a history of one entry also to dates before it.
    fn only(&self) -> Option<&Leap> { self.leaps.first().filter(|_| self.leaps.len() == 1) }

    fn active(&self, date: Epoch) -> Option<&Leap> {
        // recent dates are by far the most common, so search from the end
        self.leaps.iter().rev().find(|l| l.date <= date).or(self.only())
    }

    #[inline]
    pub fn offset_from_tai(&self, date: Epoch) -> TimeOffset {
        self.active(date).map_or(TimeOffset::ZERO, |l| -l.at(date))
    }

    /// TAI-UTC at an instant, none before the history. What is not a date is after all others.
    pub(super) fn tai_ahead(&self, date: Epoch) -> Option<TimeOffset> {
        if date.0.is_nan() { self.leaps.last() } else { self.active(date) }.map(|l| l.at(date))
    }

    fn offset_to_tai(&self, t: &DateTime, from_utc: i32) -> TimeOffset {
        let mjd = t.date.mjd();
        let in_day = TimeOffset::new(t.hour as i64 * 3600 + t.minute as i64 * 60, 0) + t.second;
        let utc_day = mjd + (t.hour * 60 + t.minute - from_utc).div_euclid(1440);
        self.leaps.iter().rev().find(|l| l.mjd <= utc_day).map_or(TimeOffset::ZERO, |l| l.at_utc(mjd, in_day))
    }

    /// The leap in progress at `date`, if any.
    fn inside_leap(&self, date: Epoch) -> Option<&Leap> { self.active(date).filter(|l| date < l.validity_start) }

    pub(crate) fn minute_duration(&self, date: Epoch) -> i64 {
        let soon = || {
            let next = self.leaps.iter().find(|l| l.date > date)?;
            (next.date.since(date) <= 60.0).then_some(next)
        };
        self.inside_leap(date).or_else(soon).map_or(60, |l| 60 + l.leap.seconds + l.leap.attos.min(1))
    }
}

fn tai_midnight(mjd: i32) -> Epoch { Epoch(TimeOffset { seconds: (mjd as i64 - 51544) * 86400 - 43200, attos: 0 }) }

/// A time scale, borrowing whatever history it needs.
#[derive(Clone, Copy)]
pub enum Scale<'a> {
    Tai, Tt, Tdb, Tcg, Tcb,
    /// GPS, Galileo, QZSS and NavIC share the same offset.
    Gps,
    Beidou,
    Utc(&'a Utc),
    /// UT1 from UTC and a UT1-UTC lookup.
    Ut1(&'a Utc, &'a dyn Fn(Epoch) -> f64),
    /// Greenwich mean sidereal time, same inputs as UT1.
    Gmst(&'a Utc, &'a dyn Fn(Epoch) -> f64),
    /// Three hours ahead of UTC, with its leap seconds.
    Glonass(&'a Utc),
    Satellite(&'a SatelliteClock),
    Clock(&'a ClockScale<'a>),
}

impl<'a> Scale<'a> {
    /// Offset to add to a TAI reading to get a reading in this scale.
    pub fn offset_from_tai(self, date: Epoch) -> TimeOffset {
        match self {
            Scale::Tai => TimeOffset::ZERO,
            Scale::Tt => TT_MINUS_TAI,
            Scale::Gps => TimeOffset { seconds: -19, attos: 0 },
            Scale::Beidou => TimeOffset { seconds: -33, attos: 0 },
            Scale::Tdb => {
                let days = date.since(Epoch::J2000) / JULIAN_DAY;
                let (s, c) = fast::sin_cos(fast::to_radians(357.53) + fast::to_radians(0.9856003) * days);
                TT_MINUS_TAI + TimeOffset::from_f64(s * (0.001658 + 2.0 * 0.000014 * c))
            }
            Scale::Tcg => TT_MINUS_TAI + TimeOffset::from_f64(6.969290134e-10 * date.since(ORIGIN)),
            Scale::Tcb => Scale::Tdb.offset_from_tai(date) + TimeOffset::from_f64(1.550519768e-8 * date.since(ORIGIN)),
            Scale::Utc(utc) => utc.offset_from_tai(date),
            Scale::Ut1(utc, dut1) => utc.offset_from_tai(date) + TimeOffset::from_f64(dut1(date)),
            Scale::Gmst(utc, dut1) => {
                let ut1 = Scale::Ut1(utc, dut1);
                let noon = DateTime { date: Date { year: 2000, month: 1, day: 1 }, hour: 12, minute: 0, second: TimeOffset::ZERO };
                let tc = date.since(ut1.to_epoch(&noon)) / JULIAN_CENTURY;
                let gmst = 24110.54841 + tc * (8640184.812866 + tc * (0.093104 + tc * -0.0000062));
                let o = TimeOffset::from_f64(gmst) + ut1.offset_from_tai(date);
                let mut s = if o.seconds < 0 { (o.seconds - 43200) % 86400 + 43200 } else { (o.seconds + 43200) % 86400 - 43200 };
                if s == 43200 && o.attos > 0 { s -= 86400; }
                TimeOffset { seconds: s, attos: o.attos }
            }
            Scale::Glonass(utc) => GLONASS_MINUS_UTC + utc.offset_from_tai(date),
            Scale::Satellite(clock) => clock.offset_from_tai(date),
            Scale::Clock(clock) => clock.offset_from_tai(date),
        }
    }

    /// Converts a calendar reading in this scale to an instant.
    pub fn to_epoch(self, t: &DateTime) -> Epoch { self.to_epoch_from(t, 0) }

    /// The same for a reading `from_utc` minutes ahead of the scale.
    pub fn to_epoch_from(self, t: &DateTime, from_utc: i32) -> Epoch {
        let minutes = (t.date.j2000_day() as i64 * 24 + t.hour as i64) * 60 + t.minute as i64 - from_utc as i64 - 720;
        let naive = Epoch(TimeOffset::new(60 * minutes, 0) + t.second);
        let to_tai = match self {
            Scale::Utc(utc) => utc.offset_to_tai(t, from_utc),
            Scale::Tai | Scale::Tt | Scale::Gps | Scale::Beidou => -self.offset_from_tai(naive),
            Scale::Satellite(clock) => clock.offset_to_tai(t, from_utc),
            // as in Orekit, a time in a leap second is one second late: in UTC it is that after midnight
            Scale::Glonass(utc) => utc.offset_to_tai(&t.later(-GLONASS_MINUS_UTC).unwrap_or(*t), from_utc) - GLONASS_MINUS_UTC,
            _ => {
                let mut offset = TimeOffset::ZERO;
                for _ in 0..8 {
                    let next = -self.offset_from_tai(naive.shifted_exact(offset));
                    if next == offset { break; }
                    offset = next;
                }
                offset
            }
        };
        naive.shifted_exact(to_tai)
    }

    /// Converts a finite instant to a calendar reading in this scale.
    pub fn to_date_time(self, date: Epoch) -> DateTime { self.to_date_time_from(date, 0) }

    /// The same for a reading `from_utc` minutes ahead of the scale.
    pub fn to_date_time_from(self, date: Epoch, from_utc: i32) -> DateTime {
        let sum = date.0 + self.offset_from_tai(date) + TimeOffset::new(60 * from_utc as i64, 0);
        let since_midnight = sum.seconds + 43200;
        let day = Date::from_j2000_day(since_midnight.div_euclid(86400) as i32);
        let in_day = TimeOffset { seconds: since_midnight.rem_euclid(86400), attos: sum.attos };
        let (leap, minute) = match self {
            Scale::Utc(u) | Scale::Glonass(u) => (u.inside_leap(date).map_or(TimeOffset::ZERO, |l| l.leap), u.minute_duration(date)),
            _ => (TimeOffset::ZERO, 60),
        };
        DateTime::from_day_time(day, in_day, leap, minute)
    }

    /// The history of the leap seconds that readings of this scale have.
    fn leaps(self) -> Option<&'a Utc> { if let Scale::Utc(utc) | Scale::Glonass(utc) = self { Some(utc) } else { None } }

    /// Whether the scale is inserting a leap second at a date.
    pub fn is_inside_leap(self, date: Epoch) -> bool { self.leaps().is_some_and(|utc| utc.inside_leap(date).is_some()) }

    /// The size of the last leap, whether or not it is over.
    pub fn leap(self, date: Epoch) -> TimeOffset { self.leaps().and_then(|utc| utc.active(date)).map_or(TimeOffset::ZERO, |l| l.leap) }

    /// Length of the minute (s) at a date, or of the next one if that begins in less than a minute and has a leap second.
    pub fn minute_duration(self, date: Epoch) -> i64 { self.leaps().map_or(60, |utc| utc.minute_duration(date)) }
}
