//! Indices for JB2008 from the files SOLFSMY.TXT and DTCFILE.TXT of Space Environment Technologies.
use super::jacchia_bowman::Indices;
use crate::gnss::{header::as_java, Lines};
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY as DAY};
use std::collections::BTreeSet;

pub struct SolarIndices {
    /// Fluxes and their means: F10, S10, M10 and Y10.
    fluxes: Vec<(Epoch, [f64; 8])>,
    /// Changes of temperature by magnetic storms, by the hour.
    storms: Vec<(Epoch, f64)>,
}

/// The words of a line as Java splits it: with an empty one before blanks at its start.
fn words(line: &str) -> Vec<&str> {
    let blank = |c: char| c == '\x0b' || c.is_ascii_whitespace();
    line.starts_with(blank).then_some("").into_iter().chain(line.split(blank).filter(|f| !f.is_empty())).collect()
}

const TOO_FAR: &str = "a day further away than in any file";

impl SolarIndices {
    pub fn parse(solfsmy: &str, dtcfile: &str, utc: &Utc) -> Result<Self, String> { Self::read(solfsmy, dtcfile, utc, &mut Reading::strict()) }

    /// Reads the two files strictly or like Orekit, which takes any day and numbers that are not finite, and does not look at the values of a second line for a date.
    pub fn read(solfsmy: &str, dtcfile: &str, utc: &Utc, how: &mut Reading) -> Result<Self, String> {
        let at = |date: Date, hour: i32| Scale::Utc(utc).to_epoch(&DateTime { date, hour, minute: 0, second: TimeOffset::ZERO });
        // only if they matter
        let mut seen = BTreeSet::new();
        let mut again = |date: Epoch, how: &Reading| !how.is_strict() && !seen.insert(date.chronological());
        let mut fluxes = Vec::new();
        for (i, line) in Lines(solfsmy).enumerate().filter(|(_, l)| !l.is_empty() && !l.starts_with('#')) {
            let mut read = || -> Option<_> {
                // year, day of the year, Julian day, 8 values, sources
                let f = words(line);
                let day = how.finite(i + 1, as_java(f.get(3)?))?;
                let whole = day as i32;
                // Julian days start at noon
                let since = whole.wrapping_sub(2_400_001);
                if !(0..200_000).contains(&since) { how.at_line(i + 1, TOO_FAR).ok()?; }
                if since.unsigned_abs() > 500_000_000 { return None; }
                let date = at(Date::from_mjd(since), 12).shifted((day - whole as f64) * DAY);
                let mut v = [0.0; 8];
                let mut values = || -> Option<()> { for (v, s) in v.iter_mut().zip(f.get(4..12)?) { *v = as_java(s)?; } Some(()) };
                if again(date, how) { if values().is_none() || v.iter().any(|v| !v.is_finite()) { how.remark(i + 1, "a second line for a date, which cannot be read"); } return Some(None); }
                values()?;
                if v.iter().any(|v| !v.is_finite()) { how.finite(i + 1, Some(f64::NAN))?; }
                Some(Some((date, v)))
            };
            fluxes.extend(read().ok_or_else(|| format!("cannot read SOLFSMY line {}", i + 1))?);
        }
        let mut seen = BTreeSet::new();
        let mut storms = Vec::new();
        for (i, line) in Lines(dtcfile).enumerate().filter(|(_, l)| !l.is_empty()) {
            let mut read = || -> Option<()> {
                let f = words(line);
                let (year, day) = (f.get(1)?.parse::<i32>().ok()?, f.get(2)?.parse::<i32>().ok()?);
                if !(1900..2200).contains(&year) || !(1..=366).contains(&day) { how.at_line(i + 1, TOO_FAR).ok()?; }
                if year.unsigned_abs() > 1_000_000 { return None; }
                let start = at(Date { year, month: 1, day: 1 }, 0).shifted(day.wrapping_sub(1) as f64 * DAY);
                for hour in 0..24 {
                    let date = start.shifted(3600.0 * hour as f64);
                    let value = f.get(3 + hour).and_then(|s| s.parse::<i32>().ok());
                    if !how.is_strict() && !seen.insert(date) { if value.is_none() { how.remark(i + 1, "a second line for a date, which cannot be read"); } continue; }
                    storms.push((date, value? as f64));
                }
                Some(())
            };
            read().ok_or_else(|| format!("cannot read DTCFILE line {}", i + 1))?;
        }
        // the first of several lines for a date counts
        fluxes.sort_by_key(|f| f.0.chronological());
        fluxes.dedup_by_key(|f| f.0);
        storms.sort_by_key(|s| s.0);
        storms.dedup_by_key(|s| s.0);
        if fluxes.len() < 2 || storms.len() < 2 { return Err("no solar indices".into()); }
        Ok(Self { fluxes, storms })
    }

    /// The indices for a date, each with its lag. None outside the files, including lags.
    pub fn at(&self, date: Epoch) -> Option<Indices> {
        let (first, last) = (self.fluxes[0].0, self.fluxes[self.fluxes.len() - 1].0);
        // a date that is not one is not before or after others
        if date < first && !first.0.is_nan() || date > last && !last.0.is_nan() { return None; }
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
    let next = table.partition_point(|e| e.0.chronological() <= date.chronological());
    if next == 0 || date.chronological() > table[table.len() - 1].0.chronological() { return None; }
    let i = (next - 1).min(table.len() - 2);
    let (a, b) = (&table[i], &table[i + 1]);
    let dt = b.0.since(a.0);
    Some(([a, b], [b.0.since(date) / dt, date.since(a.0) / dt]))
}
