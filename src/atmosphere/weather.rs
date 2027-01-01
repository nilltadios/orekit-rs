//! Solar and geomagnetic activity from CSSI space weather files (`SpaceWeather-All-v1.2.txt`).
use super::dtm2000;
use crate::gnss::{header::{as_java, plain}, Lines};
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::collections::BTreeSet;

pub struct SpaceWeather { days: Vec<Day>, span: [Epoch; 2], last_observed: Epoch, last_predicted: Epoch }

/// The days of one or more files, before all of them have been read. As in Orekit, the first of several lines for a date counts, and those before an error in a file are kept, though the dates
/// go only from the first to the last day that there was after a good file.
#[derive(Default)]
pub(crate) struct Days { days: Vec<Day>, span: Option<[Epoch; 2]>, last_observed: Option<Epoch>, last_predicted: Option<Epoch> }

/// One line: a day, or a month in the long-term predictions.
struct Day { date: Epoch, kp: [f64; 8], ap3: [f64; 8], mean_kp: f64, ap: f64, flux: f64, mean_flux: f64 }

/// Activity as NRLMSISE-00 needs it.
#[derive(Clone, Copy, Debug)]
pub struct Activity {
    /// Observed F10.7 of the previous day and its 81-day mean around the current day.
    pub flux: f64, pub mean_flux: f64,
    /// Daily magnetic index.
    pub ap: f64,
}

const DAY: f64 = 86400.0;

impl SpaceWeather {
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> { Self::read(text, utc, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, which does not look at the values of a second line for a date. It cannot use a file without the lines at which the daily and the monthly predictions begin;
    /// a strict reading takes the end of the file for them.
    pub fn read(text: &str, utc: &Utc, how: &mut Reading) -> Result<Self, String> {
        let mut days = Days::default();
        days.add(text, true, utc, how)?;
        days.finish(how)
    }

    /// The entries around a date; none outside the file's dates.
    fn around(&self, date: Epoch) -> Option<(&Day, &Day)> {
        let last = self.days.len() - 1;
        if date < self.span[0] || date > self.span[1] { return None; }
        let i = (self.days.partition_point(|d| d.date <= date) - 1).min(last - 1);
        Some((&self.days[i], &self.days[i + 1]))
    }

    /// Constant over the day, but interpolated between the long-term predictions.
    fn value(&self, date: Epoch, pick: impl Fn(&Day) -> f64) -> Option<f64> {
        if date > self.last_predicted { self.interpolated(date, pick) } else { Some(pick(self.around(date)?.0)) }
    }

    fn interpolated(&self, date: Epoch, pick: impl Fn(&Day) -> f64) -> Option<f64> {
        let (a, b) = self.around(date)?;
        let dt = b.date.since(a.date);
        Some(pick(a) * (b.date.since(date) / dt) + pick(b) * (date.since(a.date) / dt))
    }

    /// None also within the first 57 hours of the file if it does not go back as far as the magnetic indices that Orekit wants for NRLMSISE-00, although the model uses only the one of the day.
    pub fn at(&self, date: Epoch) -> Option<Activity> {
        let before = date.shifted(-36.0 * 3600.0);
        if before <= self.last_predicted && before.shifted(-21.0 * 3600.0) < self.span[0] { return None; }
        Some(Activity { flux: self.value(date.shifted(-DAY), |d| d.flux)?, mean_flux: self.value(date, |d| d.mean_flux)?, ap: self.value(date, |d| d.ap)? })
    }

    /// The day of a date, and which eighth of it this is.
    fn eighth(&self, date: Epoch, utc: &Utc) -> Option<(&Day, usize)> {
        let day = self.around(date)?.0;
        let in_day = date.since_exact(day.date) + (utc.offset_from_tai(date) - utc.offset_from_tai(day.date));
        Some((day, ((in_day.to_f64() / 3600.0 / 3.0) as usize).min(7)))
    }

    /// Magnetic indices: that of the day, those of the three hours at the date and 3, 6 and 9 hours before, and the means of the eight that end 12 and 36 hours before.
    pub fn history(&self, date: Epoch, utc: &Utc) -> Option<[f64; 7]> {
        let ago = |hours: f64| date.shifted(-hours * 3600.0);
        let daily = |date: Epoch| self.value(date, |d| d.ap);
        let one = |date: Epoch| if date < self.last_observed.shifted(DAY) { self.eighth(date, utc).map(|(day, i)| day.ap3[i]) } else { daily(date) };
        let mean = |date: Epoch| if date > self.last_predicted { daily(date) } else { (0..8).try_fold(0.0, |sum, i| Some(sum + one(date.shifted(-3.0 * 3600.0 * i as f64))?)).map(|sum| sum / 8.0) };
        Some([daily(date)?, one(date)?, one(ago(3.0))?, one(ago(6.0))?, one(ago(9.0))?, mean(ago(12.0))?, mean(ago(36.0))?])
    }

    /// Activity as DTM2000 needs it, with the delays that Orekit applies: none.
    pub fn for_dtm2000(&self, date: Epoch, utc: &Utc) -> Option<dtm2000::Indices> {
        let kp24 = self.value(date, |d| d.mean_kp)?;
        let kp3 = if date > self.last_observed { kp24 } else {
            let (day, eighth) = self.eighth(date, utc)?;
            day.kp[eighth]
        };
        Some(dtm2000::Indices { flux: self.interpolated(date, |d| d.flux)?, mean_flux: self.value(date, |d| d.mean_flux)?, kp3, kp24 })
    }
}

impl Days {
    /// Adds a file. If it is not `whole`, its days count, but not the first and last date.
    pub(crate) fn add(&mut self, text: &str, whole: bool, utc: &Utc, how: &mut Reading) -> Result<(), String> {
        let read = self.read(text, utc, how);
        // the first of several lines for a date counts
        self.days.sort_by_key(|d| d.date);
        self.days.dedup_by_key(|d| d.date);
        read?;
        if !whole { return Ok(()); }
        let (Some(first), Some(last)) = (self.days.first(), self.days.last()) else { return Err("no space weather data".into()) };
        self.span = Some([first.date, last.date]);
        Ok(())
    }

    fn read(&mut self, text: &str, utc: &Utc, how: &mut Reading) -> Result<(), String> {
        let Self { days, last_observed: observed, last_predicted: predicted, .. } = self;
        let mut seen = BTreeSet::new();
        // of the days so far
        let mut latest = days.last().map(|d| d.date);
        // whether lines like those of a day are expected
        let mut within = false;
        for (i, line) in Lines(text).enumerate() {
            let n = i + 1;
            let line = line.trim_matches(|c| c <= ' ');
            // as in Orekit, the second one comes after the monthly predictions and so covers them too
            for (start, last) in [("BEGIN DAILY_PREDICTED", &mut *observed), ("BEGIN MONTHLY_FIT", &mut *predicted)] {
                if line == start { *last = Some(latest.ok_or_else(|| format!("no days before space weather line {n}"))?); }
            }
            let line = plain(line);
            // other lines are passed over
            if line.len() != 130 || as_java(&line[..4]).is_none() {
                if line.starts_with("BEGIN ") || line.starts_with("END ") { within = line.starts_with('B'); } else if within && !line.is_empty() { how.remark(n, "a line that is not one of a day, and does not count"); }
                continue;
            }
            // Orekit reads no other file after such a date
            let mut impossible = false;
            let mut day = || -> Option<Option<Day>> {
                let number = |a: usize, b: usize| as_java(&line[a..b]);
                let int = |a: usize, b: usize| line[a..b].parse::<i32>().ok();
                let (year, month, day) = (int(0, 4)?, int(5, 7)?, int(8, 10)?);
                let date = Date::new(year, month, day);
                impossible = date.is_none();
                let date = date?;
                let date = Scale::Utc(utc).to_epoch(&DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO });
                let values = || {
                    let mut kp = [0.0; 8];
                    for (i, kp) in kp.iter_mut().enumerate() { *kp = 0.1 * number(19 + 3 * i, 21 + 3 * i)?; }
                    let mut ap3 = [0.0; 8];
                    for (i, ap) in ap3.iter_mut().enumerate() { *ap = number(47 + 4 * i, 50 + 4 * i)?; }
                    // Orekit reads these too
                    let check = |a: usize, b: usize| (whole(&line.as_bytes()[a..b]) || number(a, b).is_some()).then_some(());
                    int(99, 100)?;
                    for start in [93, 101, 107, 125] { check(start, start + 5)?; }
                    Some(Day { date, kp, ap3, mean_kp: 0.1 * number(43, 46)? / 8.0, ap: number(79, 82)?, flux: number(113, 118)?, mean_flux: number(119, 124)? })
                };
                if !how.is_strict() && !seen.insert(date) { if values().is_none() { how.remark(n, "a second line for a date, which cannot be read"); } return Some(None); }
                let day = values()?;
                if ![day.mean_kp, day.ap, day.flux, day.mean_flux].iter().chain(&day.kp).chain(&day.ap3).all(|v| v.is_finite()) { how.remark(n, "a number that is not finite"); }
                Some(Some(day))
            };
            let day = day();
            if impossible { return Err(how.end(n, "an impossible date")); }
            if let Some(day) = day.ok_or_else(|| format!("cannot read space weather line {n}"))? {
                latest = latest.max(Some(day.date));
                days.push(day);
            }
        }
        Ok(())
    }

    pub(crate) fn finish(self, how: &Reading) -> Result<SpaceWeather, String> {
        let Self { days, span, last_observed, last_predicted } = self;
        if !how.is_strict() && (last_observed.is_none() || last_predicted.is_none()) { return Err("no line at which the daily or the monthly predictions begin, without which Orekit has no indices".into()); }
        let span = span.filter(|_| days.len() > 1).ok_or("no space weather data")?;
        Ok(SpaceWeather { days, span, last_observed: last_observed.unwrap_or(span[1]), last_predicted: last_predicted.unwrap_or(span[1]) })
    }
}

/// Digits after blanks, which are a number without a doubt.
fn whole(text: &[u8]) -> bool { text.last().is_some_and(u8::is_ascii_digit) && text.iter().skip_while(|&&b| b == b' ').all(u8::is_ascii_digit) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn without_predictions_all_is_observed() {
        let span = [0.0, 1.0].map(|t| Epoch::J2000.shifted(t * DAY));
        let days = span.map(|date| Day { date, kp: [0.0; 8], ap3: [0.0; 8], mean_kp: 0.0, ap: 0.0, flux: 0.0, mean_flux: 0.0 }).into();
        let all = Days { days, span: Some(span), last_observed: None, last_predicted: None }.finish(&Reading::strict()).unwrap();
        assert!(all.last_observed == span[1] && all.last_predicted == span[1]);
    }
}
