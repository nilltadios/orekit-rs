//! EOP C04 text files of the IERS, in the layouts used until and since the 2020 series.
use super::conventions::{Conventions, ARC_SECOND};
use super::eop::{Eop, EopEntry};
use super::realizations::ItrfVersion;
use crate::time::{Date, DateTime, Scale, TimeOffset, Utc, JULIAN_DAY};

/// What the header says about the lines that follow.
#[derive(Clone, Copy)]
struct Header { itrf: Option<ItrfVersion>, layout: Layout }

#[derive(Clone, Copy, PartialEq)]
enum Layout { Unknown, Equinox, NonRotating, WithRates }

impl Header {
    fn read(&mut self, line: &str) -> Result<(), String> {
        let hash = line.starts_with('#');
        let mut words = line.trim_start_matches('#').split_whitespace();
        if (words.next(), words.next()) == (Some("EOP"), Some("(IERS)")) {
            let (year, name) = (words.next().unwrap_or(""), words.next().unwrap_or(""));
            if name.starts_with("C04") {
                self.itrf = Some(match year { "05" => ItrfVersion::I2005, "08" => ItrfVersion::I2008, "14" => ItrfVersion::I2014, "20" => ItrfVersion::I2020,
                    _ => return Err(format!("EOP C04: unknown series {year:?}")) });
                if hash { self.layout = Layout::WithRates; } else if self.layout == Layout::Unknown { self.layout = Layout::Equinox; }
            }
        } else if line.trim_start().starts_with("Date") {
            let mut columns = line.split_whitespace().skip(6);
            match columns.next() { Some("dX") => self.layout = Layout::NonRotating, Some("dPsi") => self.layout = Layout::Equinox, _ => {} }
        }
        Ok(())
    }

    /// Reads a line of values, or returns nothing if it is not one.
    fn entry(&self, line: &str, utc: &Utc, conventions: Conventions) -> Option<EopEntry> {
        let words: Vec<&str> = line.split_whitespace().collect();
        let whole = |k: usize| words.get(k).filter(|w| w.bytes().all(|c| c.is_ascii_digit()))?.parse::<i32>().ok();
        let rates = self.layout == Layout::WithRates;
        // year, month, day, and with rates the hour; then the modified Julian day
        let (dates, columns) = if rates { (5, 21) } else { (4, 16) };
        if self.layout == Layout::Unknown || words.len() != columns { return None; }
        let values: Vec<f64> = words[dates..].iter().map(|w| w.contains('.').then(|| w.parse().ok()).flatten()).collect::<Option<_>>()?;
        let date = Date::new(whole(0)?, whole(1)?, whole(2)?)?;
        let day = words[dates - 1].split('.').next()?.parse::<i32>().ok()?;
        if day != date.mjd() { return None; }
        let time = DateTime { date, hour: if rates { whole(3)? } else { 0 }, minute: 0, second: TimeOffset::ZERO };
        let epoch = Scale::Utc(utc).to_epoch(&time);
        let (x, y, ut1_utc) = (values[0] * ARC_SECOND, values[1] * ARC_SECOND, values[2]);
        let (lod, offsets, [x_rate, y_rate]) = if rates { (values[7], [values[3], values[4]], [values[5], values[6]].map(|r| r * ARC_SECOND / JULIAN_DAY)) }
            else { (values[3], [values[4], values[5]], [f64::NAN; 2]) };
        let offsets = offsets.map(|o| o * ARC_SECOND);
        let ([dx, dy], [dd_psi, dd_epsilon]) = if self.layout == Layout::Equinox { (conventions.to_pole_offsets(epoch, offsets), offsets) }
            else { (offsets, conventions.to_nutation_offsets(epoch, offsets)) };
        Some(EopEntry { date: epoch, ut1_utc, lod, x, y, x_rate, y_rate, dx, dy, dd_psi, dd_epsilon, itrf: self.itrf? })
    }
}

impl Eop {
    /// Reads EOP C04 files, usually one per year; they must not overlap.
    pub fn parse_c04<'a>(files: impl IntoIterator<Item = &'a str>, utc: &Utc, conventions: Conventions, tides: bool) -> Result<Self, String> {
        let mut entries = Vec::new();
        for text in files {
            let mut header = Header { itrf: None, layout: Layout::Unknown };
            let start = entries.len();
            for (n, line) in text.lines().enumerate() {
                match header.entry(line, utc, conventions) {
                    Some(e) => entries.push(e),
                    None if entries.len() == start => header.read(line)?,
                    None => return Err(format!("EOP C04 line {}: cannot parse {line:?}", n + 1)),
                }
            }
            if entries.len() == start { return Err("EOP C04: no data".into()); }
        }
        entries.sort_by_key(|e| e.date);
        Self::new(entries, conventions, tides)
    }
}
