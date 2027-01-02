//! EOP C04 text files of the IERS, in the layouts used until and since the 2020 series.
use super::conventions::{Conventions, ARC_SECOND};
use super::eop::{Eop, EopEntry, EopKind};
use super::realizations::ItrfVersion;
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

    fn read(&mut self, line: &str) -> Result<(), String> {
        let (rates, rest) = line.strip_prefix('#').map_or((false, line), |rest| (true, rest));
        let words: Vec<&str> = rest.split(' ').filter(|w| !w.is_empty()).take(13).collect();
        // there must be a blank after the last of `n` words
        let more = |n: usize| words.len() > n || words.len() == n && rest.ends_with(' ');
        let mut found = false;
        if let ["EOP", "(IERS)", series, name, ..] = words[..] && rest.starts_with(' ') && name.starts_with("C04") && series.len() == 2 && series.bytes().all(|c| c.is_ascii_digit()) {
            self.versions[rates as usize] = Some(match series { "05" => ItrfVersion::I2005, "08" => ItrfVersion::I2008, "14" => ItrfVersion::I2014, "20" => ItrfVersion::I2020,
                _ => return Err(format!("unknown series {series:?}")) });
            found = true;
        } else if rates { found = rest.starts_with(' ') && more(12) && words[..12] == WITH_RATES; }
        else if words.starts_with(&COLUMNS) && more(8) && matches!(words[6..8], ["dX", "dY"] | ["dPsi", "dEps"]) { (self.non_rotating, found) = (words[6] == "dX", true); }
        if found {
            self.layout = if rates { Layout::WithRates } else if self.non_rotating { Layout::NonRotating } else { Layout::Equinox };
            self.itrf = self.versions[rates as usize];
        }
        Ok(())
    }

    /// Whether a line has values, but its date or hour does not exist, or its day has too large a number.
    fn impossible(&self, line: &str) -> bool {
        let words: Vec<&str> = line.split(' ').filter(|w| !w.is_empty()).collect();
        let whole = |k: usize| words[k].split('.').next()?.parse::<i32>().ok();
        let (day, columns) = match self.layout { Layout::Unknown => return false, Layout::WithRates => (4, 21), _ => (3, 16) };
        let date = || Date::new(whole(0)?, whole(1)?, whole(2)?).filter(|_| (day == 3 || whole(3).is_some_and(|h| h < 24)) && whole(day).is_some());
        words.len() == columns && self.fits(line) && date().is_none()
    }

    /// Whether the numbers are written as in these files: with a blank or more between them, a point in all but the first ones, and no sign but a minus.
    fn fits(&self, line: &str) -> bool {
        let (rates, digits) = (self.layout == Layout::WithRates, |w: &str| !w.is_empty() && w.bytes().all(|c| c.is_ascii_digit()));
        let real = |w: &str, signed: bool| w.strip_prefix('-').filter(|_| signed).unwrap_or(w).split_once('.').is_some_and(|(a, b)| digits(a) && digits(b));
        let whole = if rates { 4 } else { 3 };
        !line.is_empty() && !line.starts_with(' ') && !line.ends_with(' ') && line.split(' ').filter(|w| !w.is_empty()).enumerate().all(|(k, w)| if k < whole || k == whole && !rates { digits(w) } else { real(w, k > whole) })
    }

    /// Reads a line of values, or returns nothing if it is not one. The error is one whose dates are wrong.
    fn entry(&self, line: &str, utc: &Utc, conventions: Conventions) -> Option<Result<EopEntry, ()>> {
        let words: Vec<&str> = line.split_whitespace().collect();
        let whole = |k: usize| words.get(k).filter(|w| w.bytes().all(|c| c.is_ascii_digit()))?.parse::<i32>().ok();
        let rates = self.layout == Layout::WithRates;
        // year, month, day, and with rates the hour; then the modified Julian day
        let (dates, columns) = if rates { (5, 21) } else { (4, 16) };
        if !self.fits(line) || rates && whole(3).is_none_or(|hour| hour > 23) { return None; }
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
        Some(Ok(EopEntry { date: epoch, ut1_utc, lod, x, y, x_rate, y_rate, dx, dy, dd_psi, dd_epsilon, itrf: self.itrf?, kind: EopKind::Final }))
    }
}

/// The days of a file.
pub(super) fn days(text: &str, utc: &Utc, conventions: Conventions, how: &mut Reading) -> Result<Vec<EopEntry>, String> {
    let mut last = 0;
    let read = read(text, utc, conventions, how, &mut last);
    // the same for a line that has a day which does not exist, for which Java has an error of its own
    if let (Err(why), Some(line)) = (&read, Lines(text).nth(last)) && WITH_VALUES.into_iter().any(|layout| Header { layout, ..Header::NEW }.impossible(line)) { how.end(last + 1, why.clone()); }
    read
}

const WITH_VALUES: [Layout; 2] = [Layout::Equinox, Layout::WithRates];

fn read(text: &str, utc: &Utc, conventions: Conventions, how: &mut Reading, last: &mut usize) -> Result<Vec<EopEntry>, String> {
    let (mut header, mut days) = (Header::NEW, Vec::new());
    for (n, line) in Lines(text).enumerate() {
        *last = n;
        if days.is_empty() {
            header.read(line).map_err(|why| format!("EOP C04 line {}: {why}", n + 1))?;
            if header.impossible(line) { return Err(format!("EOP C04 line {}: wrong date or hour", n + 1)); }
            // Orekit has no version for these days; ITRF 2014 is what it takes for files that say nothing about it
            if header.itrf.is_none() && header.layout != Layout::Unknown && (Header { itrf: Some(ItrfVersion::I2014), ..header }).entry(line, utc, conventions).is_some() { how.must(n + 1, "values before the version of the ITRF")?; header.itrf = Some(ItrfVersion::I2014); }
        }
        match header.entry(line, utc, conventions) {
            Some(Ok(day)) => days.push(day),
            None if days.is_empty() => {}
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

    /// Java has an error of its own for dates and hours that do not exist, and it names the line.
    #[test]
    fn dates_that_do_not_exist() {
        let with_rates = Header { layout: Layout::WithRates, ..Header::NEW };
        let line = |day: i32, hour: i32| format!("2020 1 {day} {hour} {}.00 0.1 0.2 -0.3 0.0001 0.0002 0.001 0.002 0.0005{}", 58848 + day, " 0.0".repeat(8));
        assert_eq!([line(1, 23), line(1, 24), line(32, 0)].map(|l| with_rates.impossible(&l)), [false, true, true]);
        let (utc, mut how) = (Utc::parse_tai_utc_dat(LEAPS).unwrap(), Reading::strict());
        let why = days(&file(1..9).replace("2020 1 3 0", "2020 1 3 24"), &utc, Conventions::Iers2010, &mut how).unwrap_err();
        assert!(how.ends() && why.contains("line 4"), "{why}");
    }
}
