//! Indices for JB2008 from the files SOLFSMY.TXT and DTCFILE.TXT of Space Environment Technologies.
use super::jacchia_bowman::Indices;
use super::outside;
use crate::errors::{Error, Orekit, Part};
use crate::gnss::{header::as_java, Lines};
use crate::reading::Reading;
use crate::time::{beyond, too_few, Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY as DAY};
use std::collections::BTreeSet;

pub struct SolarIndices {
    /// Fluxes and their means: F10, S10, M10 and Y10.
    fluxes: Vec<(Epoch, [f64; 8])>,
    /// Changes of temperature by magnetic storms, by the hour.
    storms: Vec<(Epoch, f64)>,
    /// The first and last date of the fluxes when the last good file had been read.
    span: [Epoch; 2],
}

/// The lines of several files, before all of them have been read. As in Orekit, the first of several lines for a date counts, and those before an error in a file are kept.
#[derive(Default)]
pub(crate) struct Indexed { fluxes: Vec<(Epoch, [f64; 8])>, storms: Vec<(Epoch, f64)>, span: Option<[Epoch; 2]> }

/// The words of a line as Java splits it: with an empty one before blanks at its start.
fn words(line: &str) -> Vec<&str> {
    let blank = |c: char| c == '\x0b' || c.is_ascii_whitespace();
    line.starts_with(blank).then_some("").into_iter().chain(line.split(blank).filter(|f| !f.is_empty())).collect()
}

const TOO_FAR: &str = "a day further away than in any file";

fn at(utc: &Utc, date: Date, hour: i32) -> Epoch { Scale::Utc(utc).to_epoch(&DateTime { date, hour, minute: 0, second: TimeOffset::ZERO }) }

impl Indexed {
    /// Adds a file SOLFSMY.TXT. If it is not `whole`, its days count, but not the first and last date.
    pub(crate) fn add_fluxes(&mut self, text: &str, whole: bool, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        let read = self.read_fluxes(text, utc, how);
        self.fluxes.sort_by_key(|f| f.0.chronological());
        self.fluxes.dedup_by_key(|f| f.0);
        read?;
        if !whole { return Ok(()); }
        let (Some(first), Some(last)) = (self.fluxes.first(), self.fluxes.last()) else { return Err(Error::new(Orekit::NoDataInFile, [Part::File])) };
        self.span = Some([first.0, last.0]);
        Ok(())
    }

    /// Adds a file DTCFILE.TXT.
    pub(crate) fn add_storms(&mut self, text: &str, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        let read = self.read_storms(text, utc, how);
        self.storms.sort_by_key(|s| s.0);
        self.storms.dedup_by_key(|s| s.0);
        read?;
        if self.storms.is_empty() { Err(Error::new(Orekit::NoDataInFile, [Part::File])) } else { Ok(()) }
    }

    /// Without two days Orekit does not look for the other files.
    pub(crate) fn check_fluxes(&self) -> Result<(), Error> { if self.span.is_some() && self.fluxes.len() > 1 { Ok(()) } else { Err(too_few(self.fluxes.len(), 2)) } }

    pub(crate) fn finish(self) -> Result<SolarIndices, Error> {
        let Self { fluxes, storms, span } = self;
        let span = span.filter(|_| fluxes.len() > 1).ok_or_else(|| too_few(fluxes.len(), 2))?;
        if storms.len() < 2 { return Err(too_few(storms.len(), 2)); }
        Ok(SolarIndices { fluxes, storms, span })
    }

    fn read_fluxes(&mut self, solfsmy: &str, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        // only if they matter
        let mut seen = BTreeSet::new();
        let mut again = |date: Epoch, how: &Reading| !how.is_strict() && !seen.insert(date.chronological());
        for (i, line) in Lines(solfsmy).enumerate().filter(|(_, l)| !l.is_empty() && !l.starts_with('#')) {
            let mut read = || -> Option<_> {
                // year, day of the year, Julian day, 8 values, sources
                let f = words(line);
                let word = |k: usize, how: &mut Reading| f.get(k).copied().or_else(|| how.break_off(Error::unchecked("a line with too few words")));
                let day = word(3, how)?;
                let day = how.finite(i + 1, as_java(day))?;
                let whole = day as i32;
                // Julian days start at noon
                let since = whole.wrapping_sub(2_451_545);
                if !(-51_544..148_456).contains(&since) { how.note(i as u32 + 1, TOO_FAR).ok()?; }
                let date = at(utc, Date::from_j2000_day(since), 12).shifted((day - whole as f64) * DAY);
                let mut v = [0.0; 8];
                let mut values = |how: &mut Reading| -> Option<()> { for (k, v) in v.iter_mut().enumerate() { *v = as_java(word(4 + k, how)?)?; } Some(()) };
                if again(date, how) { if values(&mut how.another()).is_none() || v.iter().any(|v| !v.is_finite()) { how.remark(i + 1, "a second line for a date, which cannot be read"); } return Some(None); }
                values(how)?;
                if v.iter().any(|v| !v.is_finite()) { how.finite(i + 1, Some(f64::NAN))?; }
                Some(Some((date, v)))
            };
            self.fluxes.extend(read().ok_or_else(|| how.error(i + 1, line))?);
        }
        Ok(())
    }

    fn read_storms(&mut self, dtcfile: &str, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        let mut seen = BTreeSet::new();
        for (i, line) in Lines(dtcfile).enumerate().filter(|(_, l)| !l.is_empty()) {
            let mut read = || -> Option<()> {
                let f = words(line);
                let word = |k: usize, how: &mut Reading| f.get(k).copied().or_else(|| how.break_off(Error::unchecked("a line with too few words")));
                let (year, day) = (word(1, how)?.parse::<i32>().ok()?, word(2, how)?.parse::<i32>().ok()?);
                if !(1900..2200).contains(&year) || !(1..=366).contains(&day) { how.note(i as u32 + 1, TOO_FAR).ok()?; }
                let first = Date::new(year, 1, 1).or_else(|e| how.break_off(e).ok_or(())).ok()?;
                let start = at(utc, first, 0).shifted(day.wrapping_sub(1) as f64 * DAY);
                for hour in 0..24 {
                    let date = start.shifted(3600.0 * hour as f64);
                    let value = f.get(3 + hour).and_then(|s| s.parse::<i32>().ok());
                    if !how.is_strict() && !seen.insert(date) { if value.is_none() { how.remark(i + 1, "a second line for a date, which cannot be read"); } continue; }
                    if value.is_none() { word(3 + hour, how)?; }
                    self.storms.push((date, value? as f64));
                }
                Some(())
            };
            read().ok_or_else(|| how.error(i + 1, line))?;
        }
        Ok(())
    }
}

impl SolarIndices {
    /// The first and the last date.
    pub fn dates(&self) -> [Epoch; 2] { self.span }

    pub fn parse(solfsmy: &str, dtcfile: &str, utc: &Utc) -> Result<Self, Error> { Self::read(solfsmy, dtcfile, utc, &mut Reading::strict()) }

    /// Reads the two files strictly or like Orekit, which takes any day and numbers that are not finite, and does not look at the values of a second line for a date.
    pub fn read(solfsmy: &str, dtcfile: &str, utc: &Utc, how: &mut Reading) -> Result<Self, Error> {
        let mut all = Indexed::default();
        all.add_fluxes(solfsmy, true, utc, how)?;
        all.add_storms(dtcfile, utc, how)?;
        all.finish()
    }

    /// The indices for a date, each with its lag. An error outside the files, including lags.
    pub fn at(&self, date: Epoch) -> Result<Indices, Error> {
        let [first, last] = self.span;
        // a date that is not one is not before or after others
        let is_outside = |date: Epoch, first: Epoch| date < first && !first.0.is_nan() || date > last && !last.0.is_nan();
        let lagged = |days: f64| {
            let date = date.shifted(-days * DAY);
            // Orekit counts five days more, in which there are no values
            let useful = || first.shifted(-5.0 * DAY);
            if date > last && is_outside(date, first) || date < first && is_outside(date, useful()) { return Err(outside(date, [useful(), last])); }
            let ([a, b], [x, y]) = between(&self.fluxes, date)?;
            Ok(move |i: usize| a.1[i] * x + b.1[i] * y)
        };
        let (one, two, five) = (lagged(1.0)?, lagged(2.0)?, lagged(5.0)?);
        if is_outside(date, first) { return Err(outside(date, self.span)); }
        let ([a, b], [x, y]) = between(&self.storms, date)?;
        Ok(Indices { f10: one(0), f10b: one(1), s10: one(2), s10b: one(3), m10: two(4), m10b: two(5), y10: five(6), y10b: five(7), storm: a.1 * x + b.1 * y })
    }
}

/// The entries around a date and their weights.
fn between<T>(table: &[(Epoch, T)], date: Epoch) -> Result<([&(Epoch, T); 2], [f64; 2]), Error> {
    let next = table.partition_point(|e| e.0.chronological() <= date.chronological());
    if next == 0 || date.chronological() > table[table.len() - 1].0.chronological() { return Err(beyond(date, table[0].0, table[table.len() - 1].0)); }
    let i = (next - 1).min(table.len() - 2);
    let (a, b) = (&table[i], &table[i + 1]);
    let dt = b.0.since(a.0);
    Ok(([a, b], [b.0.since(date) / dt, date.since(a.0) / dt]))
}
