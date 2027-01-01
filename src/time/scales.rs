use super::{ClockScale, Date, DateTime, Epoch, SatelliteClock, TimeOffset, JULIAN_CENTURY, JULIAN_DAY};
use crate::math::fast;
use crate::reading::Reading;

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
        self.offset + self.since_reference(mjd, in_day).mul(self.slope).div(NANOS)
    }

    fn since_reference(&self, mjd: i32, in_day: TimeOffset) -> TimeOffset { TimeOffset::new(mjd.wrapping_sub(self.mjd_ref) as i64 * 86400 + in_day.seconds, in_day.attos) }
}

/// The UTC scale with its full history, including the 1961-1971 drift periods.
#[derive(Clone, Debug)]
pub struct Utc {
    leaps: Vec<Leap>,
    /// Whether each leap is after the one before: offsets of a damaged file can be so large that it is not.
    ordered: bool,
}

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
    /// Builds the history from its parts in order. The drift until 1972 is added if they begin later.
    pub(super) fn from_models(models: &[Model], how: &mut Reading) -> Result<Self, String> {
        let leaps = Self::link(models).ok_or_else(|| how.end(0, "an offset is too large"))?;
        let ordered = leaps.is_sorted_by(|a, b| is_before(a.date, b.date) && a.date.0 != b.date.0);
        if !ordered { how.must(0, "the leap seconds are not in order")?; }
        Ok(Self { leaps, ordered })
    }

    /// The leaps between the parts, or nothing if an offset is too large to calculate with.
    fn link(models: &[Model]) -> Option<Vec<Leap>> {
        let mut leaps: Vec<Leap> = Vec::with_capacity(models.len());
        let drift = DRIFT.iter().map(|&(year, month, mjd_ref, millionths, slope)| {
            (Date { year, month, day: 1 }, mjd_ref, TimeOffset::new(0, millionths * 1_000_000_000_000), slope)
        });
        for (date, mjd_ref, offset, slope) in drift.filter(|_| models[0].0.year > 1968).chain(models.iter().copied()) {
            let mjd = date.mjd();
            let midnight = tai_midnight(mjd);
            if let Some(p) = leaps.last().filter(|p| p.slope != 0) { p.since_reference(mjd, TimeOffset::ZERO).mul_checked(p.slope)?; }
            let before = leaps.last().map_or(TimeOffset::ZERO, |p| p.at_utc(mjd, TimeOffset::ZERO));
            let start = midnight.shifted_exact(before);
            let dt = mjd.wrapping_sub(mjd_ref) as i64 * 86400;
            let drift = TimeOffset { seconds: 0, attos: NANOS }.mul(slope * dt.abs());
            let after = if dt < 0 { offset - drift } else { offset + drift };
            let leap = midnight.shifted_exact(after).since_exact(start).mul_checked(NANOS)?.div(NANOS + slope);
            leaps.push(Leap { date: start, validity_start: start.shifted_exact(leap), mjd, leap, offset, mjd_ref, slope,
                reference: tai_midnight(mjd_ref).shifted_exact(offset) });
        }
        Some(leaps)
    }

    pub fn leaps(&self) -> &[Leap] { &self.leaps }

    #[inline]
    /// Orekit applies a history of one entry also to dates before it.
    fn only(&self) -> Option<&Leap> { self.leaps.first().filter(|_| self.leaps.len() == 1) }

    fn active(&self, date: Epoch) -> Option<&Leap> {
        if !self.ordered || date.0.is_nan() { return self.halving(date).map(|i| &self.leaps[i]); }
        // recent dates are by far the most common, so search from the end
        self.leaps.iter().rev().find(|l| l.date <= date).or(self.only())
    }

    /// The place of the leap that Orekit finds, which depends on its way of searching if they are not in order; the last one for what is not a date.
    #[cold]
    fn halving(&self, date: Epoch) -> Option<usize> {
        let (mut from, mut to) = (0, self.leaps.len());
        while to - from > 1 {
            let middle = (from + to) / 2;
            if is_before(date, self.leaps[middle].date) { to = middle; } else { from = middle; }
        }
        (to == self.leaps.len() || !is_before(date, self.leaps[from].date)).then_some(from)
    }

    #[inline]
    pub fn offset_from_tai(&self, date: Epoch) -> TimeOffset {
        self.active(date).map_or(TimeOffset::ZERO, |l| -l.at(date))
    }

    /// TAI-UTC at an instant, none before the history.
    pub(super) fn tai_ahead(&self, date: Epoch) -> Option<TimeOffset> {
        self.active(date).map(|l| l.at(date))
    }

    fn offset_to_tai(&self, t: &DateTime, from_utc: i32) -> TimeOffset {
        let mjd = t.date.mjd();
        let in_day = TimeOffset::new(t.hour as i64 * 3600 + t.minute as i64 * 60, 0) + t.second;
        let utc_day = mjd + (t.hour * 60 + t.minute - from_utc).div_euclid(1440);
        self.leaps.iter().rev().find(|l| l.mjd <= utc_day).or(self.only()).map_or(TimeOffset::ZERO, |l| l.at_utc(mjd, in_day))
    }

    /// The leap in progress at `date`, if any.
    fn inside_leap(&self, date: Epoch) -> Option<&Leap> { self.active(date).filter(|l| is_before(date, l.validity_start)) }

    pub(crate) fn minute_duration(&self, date: Epoch) -> i64 {
        let soon = || {
            let next = if self.ordered { self.leaps.iter().find(|l| l.date > date) } else { self.leaps.get(self.halving(date).map_or(0, |i| i + 1)) }?;
            (next.date.since(date) <= 60.0).then_some(next)
        };
        self.inside_leap(date).or_else(soon).map_or(60, |l| 60 + l.leap.seconds + l.leap.attos.min(1))
    }
}

/// What is not a date is after all others, as in Java.
fn is_before(a: Epoch, b: Epoch) -> bool { !a.0.is_nan() && (b.0.is_nan() || a < b) }

/// Days wrap around as in Java.
fn tai_midnight(mjd: i32) -> Epoch { Epoch(TimeOffset { seconds: mjd.wrapping_sub(51544) as i64 * 86400 - 43200, attos: 0 }) }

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
                let mut s = if o.seconds < 0 { o.seconds.wrapping_sub(43200) % 86400 + 43200 } else { o.seconds.wrapping_add(43200) % 86400 - 43200 };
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

    /// Converts an instant to a calendar reading in this scale. What is not a date is 2000-01-01 at a time that is not a number, and an infinite one the first or the last day that there can be, as in Orekit.
    pub fn to_date_time(self, date: Epoch) -> DateTime { self.to_date_time_from(date, 0) }

    /// The same for a reading `from_utc` minutes ahead of the scale.
    pub fn to_date_time_from(self, date: Epoch, from_utc: i32) -> DateTime {
        if !date.0.is_finite() {
            let at = |date, hour, minute, second| DateTime { date, hour, minute, second };
            return if date.0.is_nan() { at(Date { year: 2000, month: 1, day: 1 }, 0, 0, TimeOffset::NAN) }
                else if date.0.seconds < 0 { at(Date::from_j2000_day(i32::MIN), 0, 0, TimeOffset::ZERO) }
                else { at(Date::from_j2000_day(i32::MAX), 23, 59, TimeOffset { seconds: 59, attos: 999_000_000_000_000_000 }) };
        }
        let sum = date.0 + self.offset_from_tai(date) + TimeOffset::new(60 * from_utc as i64, 0);
        // at the ends of what 64 bits can hold this begins again from the other end, as in Java
        let since_midnight = sum.seconds.wrapping_add(43200);
        let in_day = TimeOffset { seconds: since_midnight.rem_euclid(86400), attos: sum.attos };
        let day = Date::from_j2000_day((since_midnight.wrapping_sub(in_day.seconds) / 86400) as i32);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gmst_offset_from_tai_wraps_on_infinite_epochs() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let gmst = Scale::Gmst(&utc, &|_| 0.0);
        let past = gmst.offset_from_tai(Epoch::PAST_INFINITY);
        let future = gmst.offset_from_tai(Epoch::FUTURE_INFINITY);
        assert_eq!(past.seconds, -55809);
        assert_eq!(future.seconds, 55808);
    }

    #[test]
    fn a_history_of_one_entry_holds_before_it_both_ways() {
        let utc = Utc::parse_tai_utc_dat(" 1961 JAN  1 =JD 2437300.5  TAI-UTC=   1.4000000 S + (MJD - 37300.) X 0.000864 S").unwrap();
        let day = DateTime { date: Date::new(1957, 10, 1).unwrap(), hour: 0, minute: 0, second: TimeOffset::ZERO };
        let date = Scale::Utc(&utc).to_epoch(&day);
        // 1.4 s - 1188 days of 0.000864 s
        assert_eq!(date.since_exact(Scale::Tai.to_epoch(&day)), TimeOffset::new(0, 373_568_000_000_000_000));
        assert_eq!(Scale::Utc(&utc).to_date_time(date), day);
    }
}
