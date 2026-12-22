//! Indices for JB2008 from the files SOLFSMY.TXT and DTCFILE.TXT of Space Environment Technologies.
use super::jacchia_bowman::Indices;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY as DAY};

pub struct SolarIndices {
    /// Fluxes and their means: F10, S10, M10 and Y10.
    fluxes: Vec<(Epoch, [f64; 8])>,
    /// Changes of temperature by magnetic storms, by the hour.
    storms: Vec<(Epoch, f64)>,
}

impl SolarIndices {
    pub fn parse(solfsmy: &str, dtcfile: &str, utc: &Utc) -> Result<Self, String> {
        let at = |date: Date, hour: i32| Scale::Utc(utc).to_epoch(&DateTime { date, hour, minute: 0, second: TimeOffset::ZERO });
        let number = |s: &str| s.parse::<f64>().ok().filter(|v| v.is_finite());
        let mut fluxes = Vec::new();
        for (i, line) in solfsmy.lines().enumerate().filter(|(_, l)| !l.is_empty() && !l.starts_with('#')) {
            let read = || -> Option<_> {
                let f: Vec<&str> = line.split_whitespace().collect();
                // year, day of the year, Julian day, 8 values, sources
                let day = number(f.get(2)?)?;
                let whole = day as i32;
                let mut v = [0.0; 8];
                for (v, s) in v.iter_mut().zip(f.get(3..11)?) { *v = number(s)?; }
                // Julian days start at noon
                let date = Date::from_mjd(whole.checked_sub(2_400_001).filter(|d| (0..200_000).contains(d))?);
                Some((at(date, 12).shifted((day - whole as f64) * DAY), v))
            };
            fluxes.push(read().ok_or_else(|| format!("cannot read SOLFSMY line {}", i + 1))?);
        }
        let mut storms = Vec::new();
        for (i, line) in dtcfile.lines().enumerate().filter(|(_, l)| !l.is_empty()) {
            let mut read = || -> Option<()> {
                let f: Vec<&str> = line.split_whitespace().collect();
                let (year, day) = (f.get(1)?.parse().ok()?, f.get(2)?.parse::<i32>().ok()?);
                if !(1900..2200).contains(&year) || !(1..=366).contains(&day) { return None; }
                let start = at(Date { year, month: 1, day: 1 }, 0).shifted((day - 1) as f64 * DAY);
                for (hour, s) in f.get(3..27)?.iter().enumerate() { storms.push((start.shifted(3600.0 * hour as f64), s.parse::<i32>().ok()? as f64)); }
                Some(())
            };
            read().ok_or_else(|| format!("cannot read DTCFILE line {}", i + 1))?;
        }
        // the first of several lines for a date counts
        fluxes.sort_by_key(|f| f.0);
        fluxes.dedup_by_key(|f| f.0);
        storms.sort_by_key(|s| s.0);
        storms.dedup_by_key(|s| s.0);
        if fluxes.len() < 2 || storms.len() < 2 { return Err("no solar indices".into()); }
        Ok(Self { fluxes, storms })
    }

    /// The indices for a date, each with its lag. None outside the files, including lags.
    pub fn at(&self, date: Epoch) -> Option<Indices> {
        let (first, last) = (self.fluxes[0].0, self.fluxes[self.fluxes.len() - 1].0);
        if date < first || date > last { return None; }
        let lagged = |days: f64| {
            let date = date.shifted(-days * DAY);
            let ([a, b], [x, y]) = between(&self.fluxes, date)?;
            Some(move |i: usize| a.1[i] * x + b.1[i] * y)
        };
        let (one, two, five) = (lagged(1.0)?, lagged(2.0)?, lagged(5.0)?);
        let ([a, b], [x, y]) = between(&self.storms, date)?;
        Some(Indices { f10: one(0), f10b: one(1), s10: one(2), s10b: one(3), m10: two(4), m10b: two(5), y10: five(6), y10b: five(7), storm: a.1 * x + b.1 * y })
    }
}

/// The entries around a date and their weights.
fn between<T>(table: &[(Epoch, T)], date: Epoch) -> Option<([&(Epoch, T); 2], [f64; 2])> {
    let next = table.partition_point(|e| e.0 <= date);
    if next == 0 || date > table[table.len() - 1].0 { return None; }
    let i = (next - 1).min(table.len() - 2);
    let (a, b) = (&table[i], &table[i + 1]);
    let dt = b.0.since(a.0);
    Some(([a, b], [b.0.since(date) / dt, date.since(a.0) / dt]))
}
