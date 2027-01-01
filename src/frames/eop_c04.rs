//! EOP C04 text files of the IERS, in the layouts used until and since the 2020 series.
use super::conventions::{Conventions, ARC_SECOND};
use super::eop::{Eop, EopEntry, EopKind};
use super::realizations::ItrfVersion;
use crate::errors::{Error, Orekit, Part};
use crate::gnss::Lines;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Scale, TimeOffset, Utc, JULIAN_DAY};

/// What the header says about the lines that follow.
#[derive(Clone, Copy)]
struct Header {
    itrf: Option<ItrfVersion>,
    layout: Layout,
    /// The versions that lines without and with a `#` name. Orekit has a reader for each of the two layouts.
    versions: [Option<ItrfVersion>; 2],
    /// Whether the layout without rates has offsets for the CIO.
    non_rotating: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Layout { Unknown, Equinox, NonRotating, WithRates }

const COLUMNS: [&str; 6] = ["Date", "MJD", "x", "y", "UT1-UTC", "LOD"];
const WITH_RATES: [&str; 12] = ["YR", "MM", "DD", "H", "MJD", "x(\")", "y(\")", "UT1-UTC(s)", "dX(\")", "dY(\")", "xrt(\")", "yrt'\")"];

impl Header {
    const NEW: Self = Self { itrf: None, layout: Layout::Unknown, versions: [None; 2], non_rotating: false };

    fn read(&mut self, line: &str, how: &mut Reading) -> Result<(), Error> {
        let (rates, rest) = line.strip_prefix('#').map_or((false, line), |rest| (true, rest));
        let words: Vec<&str> = rest.split(' ').filter(|w| !w.is_empty()).take(13).collect();
        // there must be a blank after the last of `n` words
        let more = |n: usize| words.len() > n || words.len() == n && rest.ends_with(' ');
        let mut found = false;
        if let ["EOP", "(IERS)", series, name, ..] = words[..] && rest.starts_with(' ') && name.starts_with("C04") && series.len() == 2 && series.bytes().all(|c| c.is_ascii_digit()) {
            self.versions[rates as usize] = Some(match series { "05" => ItrfVersion::I2005, "08" => ItrfVersion::I2008, "14" => ItrfVersion::I2014, "20" => ItrfVersion::I2020,
                _ => return Err(how.wrong(Error::new(Orekit::NoSuchItrfFrame, [series.into()]))) });
            found = true;
        } else if rates { found = rest.starts_with(' ') && more(12) && words[..12] == WITH_RATES; }
        else if words.starts_with(&COLUMNS) && more(8) && matches!(words[6..8], ["dX", "dY"] | ["dPsi", "dEps"]) { (self.non_rotating, found) = (words[6] == "dX", true); }
        if found {
            self.layout = if rates { Layout::WithRates } else if self.non_rotating { Layout::NonRotating } else { Layout::Equinox };
            self.itrf = self.versions[rates as usize];
        }
        Ok(())
    }

    /// Whether the numbers are written as in these files: with a blank or more between them, a point in all but the first ones, and no sign but a minus.
    fn fits(&self, line: &str) -> bool {
        let (rates, digits) = (self.layout == Layout::WithRates, |w: &str| !w.is_empty() && w.bytes().all(|c| c.is_ascii_digit()));
        let real = |w: &str, signed: bool| w.strip_prefix('-').filter(|_| signed).unwrap_or(w).split_once('.').is_some_and(|(a, b)| digits(a) && digits(b));
        let whole = if rates { 4 } else { 3 };
        !line.is_empty() && !line.starts_with(' ') && !line.ends_with(' ') && line.split(' ').filter(|w| !w.is_empty()).enumerate().all(|(k, w)| if k < whole || k == whole && !rates { digits(w) } else { real(w, k > whole) })
    }

    /// Reads a line of values, or returns nothing if it is not one. Without a version it is for ITRF 2014, which is what Orekit takes for files that say nothing about it.
    fn entry(&self, line: &str, utc: &Utc, conventions: Conventions, how: &mut Reading) -> Option<Result<EopEntry, Error>> {
        let words: Vec<&str> = line.split_whitespace().collect();
        let rates = self.layout == Layout::WithRates;
        // year, month, day, and with rates the hour; then the modified Julian day
        let (dates, columns) = if rates { (5, 21) } else { (4, 16) };
        if self.layout == Layout::Unknown || words.len() != columns || !self.fits(line) { return None; }
        let values: Vec<f64> = words[dates..].iter().map(|w| w.contains('.').then(|| w.parse().ok()).flatten()).collect::<Option<_>>()?;
        let whole = |k: usize| words[k].split('.').next().unwrap_or("").parse::<i32>().map_err(|_| Error::unchecked(format!("{} for a whole number", words[k])));
        let date = || Date::new(whole(0)?, whole(1)?, whole(2)?).and_then(|date| Ok((date, whole(dates - 1)?)));
        let (date, day) = match date() { Ok(date) => date, Err(e) => return Some(Err(how.stop(e))) };
        if date.mjd() != day { return Some(Err(how.wrong(Error::new(Orekit::InconsistentDatesInIersFile, [Part::File, date.year.into(), date.month.into(), date.day.into(), day.into()])))); }
        let hour = if rates { whole(3).and_then(|hour| DateTime::check_time(hour, 0, TimeOffset::ZERO).map(|()| hour)) } else { Ok(0) };
        let hour = match hour { Ok(hour) => hour, Err(e) => return Some(Err(how.stop(e))) };
        let time = DateTime { date, hour, minute: 0, second: TimeOffset::ZERO };
        let epoch = Scale::Utc(utc).to_epoch(&time);
        let (x, y, ut1_utc) = (values[0] * ARC_SECOND, values[1] * ARC_SECOND, values[2]);
        let (lod, offsets, [x_rate, y_rate]) = if rates { (values[7], [values[3], values[4]], [values[5], values[6]].map(|r| r * ARC_SECOND / JULIAN_DAY)) }
            else { (values[3], [values[4], values[5]], [f64::NAN; 2]) };
        let offsets = offsets.map(|o| o * ARC_SECOND);
        let ([dx, dy], [dd_psi, dd_epsilon]) = if self.layout == Layout::Equinox { (conventions.to_pole_offsets(epoch, offsets), offsets) }
            else { (offsets, conventions.to_nutation_offsets(epoch, offsets)) };
        Some(Ok(EopEntry { date: epoch, ut1_utc, lod, x, y, x_rate, y_rate, dx, dy, dd_psi, dd_epsilon, itrf: self.itrf.unwrap_or(ItrfVersion::I2014), kind: EopKind::Final }))
    }
}

/// The days of a file.
pub(super) fn days(text: &str, utc: &Utc, conventions: Conventions, how: &mut Reading) -> Result<Vec<EopEntry>, Error> {
    let (mut header, mut days) = (Header::NEW, Vec::new());
    for (n, line) in (1..).zip(Lines(text)) {
        if days.is_empty() { header.read(line, how)?; }
        match header.entry(line, utc, conventions, how) {
            Some(day) => {
                let day = day?;
                // Orekit has no version for these days
                if days.is_empty() && header.itrf.is_none() { how.lost(n, "values before the version of the ITRF")?; }
                days.push(day);
            }
            None if days.is_empty() => {}
            None => return Err(how.error(n, line)),
        }
    }
    if days.is_empty() { Err(Error::new(Orekit::NotASupportedIersDataFile, [Part::File])) } else { Ok(days) }
}

impl Eop {
    /// Reads EOP C04 files, usually one per year; they must not overlap.
    pub fn parse_c04<'a>(files: impl IntoIterator<Item = &'a str>, utc: &Utc, conventions: Conventions, tides: bool) -> Result<Self, Error> {
        let mut entries = Vec::new();
        for text in files {
            entries.extend(days(text, utc, conventions, &mut Reading::strict())?);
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
