//! Solar and geomagnetic activity from CSSI space weather files (`SpaceWeather-All-v1.2.txt`).
use super::dtm2000;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};

pub struct SpaceWeather { days: Vec<Day>, last_observed: Epoch, last_predicted: Epoch }

/// One line: a day, or a month in the long-term predictions.
struct Day { date: Epoch, kp: [f64; 8], mean_kp: f64, ap: f64, flux: f64, mean_flux: f64 }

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
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> {
        let mut days: Vec<Day> = Vec::new();
        let latest = |days: &[Day]| days.iter().map(|d| d.date).max();
        let (mut last_observed, mut last_predicted) = (None, None);
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line == "BEGIN DAILY_PREDICTED" { last_observed = latest(&days); }
            // as in Orekit, this comes after the monthly predictions and so covers them too
            if line == "BEGIN MONTHLY_FIT" { last_predicted = latest(&days); }
            if line.len() != 130 || !line.is_ascii() || line[..4].parse::<f64>().is_err() { continue; }
            let day = || -> Option<Day> {
                let number = |a: usize, b: usize| line[a..b].trim().parse::<f64>().ok();
                let int = |a: usize, b: usize| line[a..b].trim().parse::<i32>().ok();
                let date = Date::new(int(0, 4)?, int(5, 7)?, int(8, 10)?)?;
                let date = Scale::Utc(utc).to_epoch(&DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO });
                let mut kp = [0.0; 8];
                for (i, kp) in kp.iter_mut().enumerate() { *kp = 0.1 * number(19 + 3 * i, 21 + 3 * i)?; }
                Some(Day { date, kp, mean_kp: 0.1 * number(43, 46)? / 8.0, ap: number(79, 82)?, flux: number(113, 118)?, mean_flux: number(119, 124)? })
            };
            days.push(day().ok_or_else(|| format!("cannot read space weather line {}", i + 1))?);
        }
        // the first of several lines for a date counts
        days.sort_by_key(|d| d.date);
        days.dedup_by_key(|d| d.date);
        if days.len() < 2 { return Err("no space weather data".into()); }
        let last = days[days.len() - 1].date;
        Ok(Self { days, last_observed: last_observed.unwrap_or(last), last_predicted: last_predicted.unwrap_or(last) })
    }

    /// The entries around a date; none outside the file's dates.
    fn around(&self, date: Epoch) -> Option<(&Day, &Day)> {
        let last = self.days.len() - 1;
        if date < self.days[0].date || date > self.days[last].date { return None; }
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

    pub fn at(&self, date: Epoch) -> Option<Activity> {
        Some(Activity { flux: self.value(date.shifted(-DAY), |d| d.flux)?, mean_flux: self.value(date, |d| d.mean_flux)?, ap: self.value(date, |d| d.ap)? })
    }

    /// Activity as DTM2000 needs it, with the delays that Orekit applies: none.
    pub fn for_dtm2000(&self, date: Epoch, utc: &Utc) -> Option<dtm2000::Indices> {
        let kp24 = self.value(date, |d| d.mean_kp)?;
        let kp3 = if date > self.last_observed { kp24 } else {
            let day = self.around(date)?.0;
            let in_day = date.since_exact(day.date) + (utc.offset_from_tai(date) - utc.offset_from_tai(day.date));
            day.kp[((in_day.to_f64() / 3600.0 / 3.0) as usize).min(7)]
        };
        Some(dtm2000::Indices { flux: self.interpolated(date, |d| d.flux)?, mean_flux: self.value(date, |d| d.mean_flux)?, kp3, kp24 })
    }
}
