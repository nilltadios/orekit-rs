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

    /// Reads a line of values, or returns nothing if it is not one. The error is one whose dates are wrong.
    fn entry(&self, line: &str, utc: &Utc, conventions: Conventions) -> Option<Result<EopEntry, ()>> {
        let words: Vec<&str> = line.split_whitespace().collect();
        let whole = |k: usize| words.get(k).filter(|w| w.bytes().all(|c| c.is_ascii_digit()))?.parse::<i32>().ok();
        let rates = self.layout == Layout::WithRates;
        // year, month, day, and with rates the hour; then the modified Julian day
        let (dates, columns) = if rates { (5, 21) } else { (4, 16) };
        if self.layout == Layout::Unknown || words.len() != columns { return None; }
        let values: Vec<f64> = words[dates..].iter().map(|w| w.contains('.').then(|| w.parse().ok()).flatten()).collect::<Option<_>>()?;
        let day = words[dates - 1].split('.').next()?.parse::<i32>().ok()?;
        let Some(date) = Date::new(whole(0)?, whole(1)?, whole(2)?).filter(|d| d.mjd() == day) else { return Some(Err(())) };
        let time = DateTime { date, hour: if rates { whole(3)? } else { 0 }, minute: 0, second: TimeOffset::ZERO };
        let epoch = Scale::Utc(utc).to_epoch(&time);
        let (x, y, ut1_utc) = (values[0] * ARC_SECOND, values[1] * ARC_SECOND, values[2]);
        let (lod, offsets, [x_rate, y_rate]) = if rates { (values[7], [values[3], values[4]], [values[5], values[6]].map(|r| r * ARC_SECOND / JULIAN_DAY)) }
            else { (values[3], [values[4], values[5]], [f64::NAN; 2]) };
        let offsets = offsets.map(|o| o * ARC_SECOND);
        let ([dx, dy], [dd_psi, dd_epsilon]) = if self.layout == Layout::Equinox { (conventions.to_pole_offsets(epoch, offsets), offsets) }
            else { (offsets, conventions.to_nutation_offsets(epoch, offsets)) };
        Some(Ok(EopEntry { date: epoch, ut1_utc, lod, x, y, x_rate, y_rate, dx, dy, dd_psi, dd_epsilon, itrf: self.itrf? }))
    }
}

/// The days of a file.
pub(super) fn days(text: &str, utc: &Utc, conventions: Conventions) -> Result<Vec<EopEntry>, String> {
    let (mut header, mut days) = (Header { itrf: None, layout: Layout::Unknown }, Vec::new());
    for (n, line) in text.lines().enumerate() {
        match header.entry(line, utc, conventions) {
            Some(Ok(day)) => days.push(day),
            None if days.is_empty() => header.read(line)?,
            _ => return Err(format!("EOP C04 line {}: cannot parse {line:?}", n + 1)),
        }
    }
    if days.is_empty() { Err("EOP C04: no data".into()) } else { Ok(days) }
}

impl Eop {
    /// Reads EOP C04 files, usually one per year; they must not overlap.
    pub fn parse_c04<'a>(files: impl IntoIterator<Item = &'a str>, utc: &Utc, conventions: Conventions, tides: bool) -> Result<Self, String> {
        let mut entries = Vec::new();
        for text in files {
            entries.extend(days(text, utc, conventions)?);
        }
        entries.sort_by_key(|e| e.date);
        Self::new(entries, conventions, tides)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LEAPS: &str = " 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S\n";
    const HEADER: &str = "# EOP (IERS) 20 C04 TIME SERIES\n";

    fn file(days: impl Iterator<Item = i32>) -> String {
        days.fold(HEADER.into(), |s, d| s + &format!("2020 1 {d} 0 {}.00 0.1 0.2 -0.3 0.0001 0.0002 0.001 0.002 0.0005{}\n", 58848 + d, " 0.0".repeat(8)))
    }

    #[test]
    fn reads_files_in_any_order_and_refuses_bad_ones() {
        let utc = Utc::parse_tai_utc_dat(LEAPS).unwrap();
        let read = |files: &[String]| Eop::parse_c04(files.iter().map(String::as_str), &utc, Conventions::Iers2010, false);
        let eop = read(&[file(5..9), file(1..5)]).unwrap();
        assert_eq!(eop.entries().len(), 8);
        assert!(eop.entries().iter().all(|e| e.itrf == ItrfVersion::I2020 && e.x_rate == 0.001 * ARC_SECOND / JULIAN_DAY));
        assert!(read(&[file(1..5), file(4..9)]).is_err(), "overlap");
        assert!(read(&[file(1..3)]).is_err(), "too few days");
        assert!(read(&[file(1..9).replace("58851.00", "58852.00")]).is_err(), "day and date disagree");
        assert!(read(&[file(1..9).replace("58849.00", "58850.00")]).is_err(), "also in the first line");
        assert!(read(&[HEADER.into()]).is_err(), "no data");
    }
}
