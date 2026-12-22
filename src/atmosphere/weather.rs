//! Solar and geomagnetic activity from CSSI space weather files (`SpaceWeather-All-v1.2.txt`).
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};

pub struct SpaceWeather { days: Vec<Day>, last_predicted: Epoch }

/// One line: a day, or a month in the long-term predictions.
struct Day { date: Epoch, ap: f64, flux: f64, mean_flux: f64 }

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
        let mut last_predicted = None;
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            // as in Orekit, this comes after the monthly predictions and so covers them too
            if line == "BEGIN MONTHLY_FIT" { last_predicted = latest(&days); }
            if line.len() != 130 || !line.is_ascii() || line[..4].parse::<f64>().is_err() { continue; }
            let day = || -> Option<Day> {
                let number = |a: usize, b: usize| line[a..b].trim().parse::<f64>().ok();
                let int = |a: usize, b: usize| line[a..b].trim().parse::<i32>().ok();
                let date = Date::new(int(0, 4)?, int(5, 7)?, int(8, 10)?)?;
                let date = Scale::Utc(utc).to_epoch(&DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO });
                Some(Day { date, ap: number(79, 82)?, flux: number(113, 118)?, mean_flux: number(119, 124)? })
            };
            days.push(day().ok_or_else(|| format!("cannot read space weather line {}", i + 1))?);
        }
        // the first of several lines for a date counts
        days.sort_by_key(|d| d.date);
        days.dedup_by_key(|d| d.date);
        if days.len() < 2 { return Err("no space weather data".into()); }
        let last_predicted = last_predicted.unwrap_or(days[days.len() - 1].date);
        Ok(Self { days, last_predicted })
    }

    /// None outside the file's dates.
    fn value(&self, date: Epoch, pick: impl Fn(&Day) -> f64) -> Option<f64> {
        let last = self.days.len() - 1;
        if date < self.days[0].date || date > self.days[last].date { return None; }
        let i = (self.days.partition_point(|d| d.date <= date) - 1).min(last - 1);
        let (a, b) = (&self.days[i], &self.days[i + 1]);
        if date <= self.last_predicted { return Some(pick(a)); }
        let dt = b.date.since(a.date);
        Some(pick(a) * (b.date.since(date) / dt) + pick(b) * (date.since(a.date) / dt))
    }

    pub fn at(&self, date: Epoch) -> Option<Activity> {
        Some(Activity { flux: self.value(date.shifted(-DAY), |d| d.flux)?, mean_flux: self.value(date, |d| d.mean_flux)?, ap: self.value(date, |d| d.ap)? })
    }
}
