//! Earth orientation from Bulletins A and B of the IERS, and from its files in XML and CSV.
use super::conventions::{Conventions, ARC_SECOND};
use super::eop::{finals, Eop, EopEntry, EopKind};
use super::eop_c04;
use super::realizations::{ItrfVersion, ItrfVersions};
use crate::ccsds::{Event, Reader};
use crate::errors::{Error, Hipparchus, Orekit, Part as Of};
use crate::gnss::{header::as_java, sinex::Sinex};
use crate::time::{parse_month, unexpected_end, Date, DateTime, Scale, TimeOffset, Utc, JULIAN_DAY};
use crate::gnss::Lines;
use crate::pattern::{glued, matched, Part::{self, *}};
use crate::reading::Reading;
use std::collections::BTreeMap;
use std::rc::Rc;

const MILLI: f64 = 1.0e-3;
const BLANK: [char; 2] = [' ', '\t'];

type Outcome<T = ()> = Result<T, Error>;
/// Lines with their numbers.
type Rows<'a> = std::iter::Zip<std::ops::RangeFrom<usize>, Lines<'a>>;

/// Files of the IERS. `Finals` are those for [`Eop::parse_finals`] and `C04` those for [`Eop::parse_c04`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EopFormat { BulletinA, BulletinB, Xml, Csv, Finals, C04 }

/// Day of publication and file name. Where files have values for the same day, those of the greatest origin are used.
type Origin = (i32, Rc<str>);

/// What a file says about a day, NaN where it says nothing, and the origins of three groups of values.
struct Values { mjd: i32, entry: EopEntry, from: [Origin; 3] }

/// Pole, UT1 and length of day; then corrections of the nutation; then offsets of the celestial pole.
#[derive(Clone, Copy, PartialEq)]
enum Group { Pole, Nutation, Offsets }

impl Values {
    /// Adds what another file says about the same day.
    fn merge(&mut self, other: &Self) {
        let newest = [0, 1, 2].map(|k| self.from[k] >= other.from[k]);
        let (a, b) = (&mut self.entry, &other.entry);
        if !newest[0] { (a.itrf, a.kind) = (b.itrf, b.kind); }
        for (k, a, b) in [
            (0, &mut a.ut1_utc, b.ut1_utc), (0, &mut a.lod, b.lod), (0, &mut a.x, b.x), (0, &mut a.y, b.y), (0, &mut a.x_rate, b.x_rate), (0, &mut a.y_rate, b.y_rate),
            (1, &mut a.dd_psi, b.dd_psi), (1, &mut a.dd_epsilon, b.dd_epsilon), (2, &mut a.dx, b.dx), (2, &mut a.dy, b.dy),
        ] { if a.is_nan() || !b.is_nan() && !newest[k] { *a = b; } }
        for (a, b) in self.from.iter_mut().zip(&other.from) { if *b > *a { *a = b.clone(); } }
    }
}

impl Eop {
    /// Reads files, given by format, name and text, in any order. The name decides which lines of `versions` apply.
    pub fn parse_files<'a>(files: impl IntoIterator<Item = (EopFormat, &'a str, &'a str)>, utc: &Utc, conventions: Conventions, tides: bool, versions: &ItrfVersions) -> Outcome<Self> {
        Self::read_files(files, utc, conventions, tides, versions, &mut Reading::strict())
    }

    /// The same, strictly or like Orekit. What is wrong begins with the name of the file.
    pub fn read_files<'a>(files: impl IntoIterator<Item = (EopFormat, &'a str, &'a str)>, utc: &Utc, conventions: Conventions, tides: bool, versions: &ItrfVersions, how: &mut Reading) -> Outcome<Self> {
        let mut days = Days::new(utc, conventions, versions);
        for (format, name, text) in files {
            let mut own = how.another();
            let read = days.add(format, name, text, &mut own);
            how.take(own, name);
            read.map_err(|e| e.of_file(name))?;
        }
        days.finish(tides)
    }

    /// From the estimates in a SINEX file, for the time that the file covers. As in Orekit, the values of the first estimate are used again in the first and in the last
    /// five seconds of that time, so those of the last one do not hold until its end. An estimate for one of these seconds is kept. The rates of the pole are zero, and so are corrections of the nutation that the file does not have.
    pub fn from_sinex(file: &Sinex, conventions: Conventions, tides: bool, itrf: ItrfVersion) -> Outcome<Self> { Self::read_sinex(file, conventions, tides, itrf, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, for which the pole, the length of day and UT1-UTC are 0 where the file does not have them.
    pub fn read_sinex(file: &Sinex, conventions: Conventions, tides: bool, itrf: ItrfVersion, how: &mut Reading) -> Outcome<Self> {
        let mut found: Vec<_> = file.orientation.iter().collect();
        found.sort_by_key(|o| o.date);
        let first = *found.first().ok_or_else(|| Error::unchecked("the file has no Earth orientation"))?;
        let (start, end) = file.header.start.zip(file.header.end).filter(|h| h.1.is_finite()).ok_or_else(|| Error::unchecked("the file does not say what time it covers"))?;
        let near = |i: i64| [start.shifted_exact(TimeOffset::new(i, 0)), end.shifted_exact(if i == 0 { TimeOffset::new(0, -1) } else { TimeOffset::new(-i, 0) })];
        if found.iter().any(|o| o.values[..4].iter().any(|v| v.is_nan())) { how.lost(0, "the pole, the length of day or UT1-UTC is missing")?; }
        let ends = (0..5).flat_map(near).map(|date| (date, first.values));
        let mut entries = found.iter().map(|o| (o.date, o.values)).chain(ends).map(|(date, values)| {
            let [x, y, lod, ut1_utc, psi, epsilon, dx, dy] = values.map(|v| if v.is_nan() { 0.0 } else { v });
            let [pole_x, pole_y] = if dx != 0.0 && dy != 0.0 { [dx, dy] } else { conventions.to_pole_offsets(date, [psi, epsilon]) };
            let [dd_psi, dd_epsilon] = if psi != 0.0 && epsilon != 0.0 { [psi, epsilon] } else { conventions.to_nutation_offsets(date, [dx, dy]) };
            EopEntry { date, ut1_utc, lod, x, y, x_rate: 0.0, y_rate: 0.0, dx: pole_x, dy: pole_y, dd_psi, dd_epsilon, itrf, kind: EopKind::Rapid }
        }).collect::<Vec<_>>();
        entries.sort_by_key(|e| e.date);
        entries.dedup_by_key(|e| e.date);
        Self::new(entries, conventions, tides)
    }
}

/// The days of files that are read one after the other.
pub(crate) struct Days<'a> {
    utc: &'a Utc,
    conventions: Conventions,
    versions: &'a ItrfVersions,
    days: Vec<Values>,
    /// Day of publication of the last Bulletin A. Orekit gives the origin that is here at first also to what a line does not have; there it competes with real ones only where both have no value.
    published: Origin,
    nowhere: Origin,
}

impl<'a> Days<'a> {
    pub fn new(utc: &'a Utc, conventions: Conventions, versions: &'a ItrfVersions) -> Self {
        let nowhere: Origin = (0, "dummy".into());
        Self { utc, conventions, versions, days: Vec::new(), published: nowhere.clone(), nowhere }
    }

    /// Reads a file. After an error, none of its days are there.
    pub fn add(&mut self, format: EopFormat, name: &str, text: &str, how: &mut Reading) -> Outcome {
        let start = self.days.len();
        let mut file = File { name: name.into(), text, all: self };
        let read = match format {
            EopFormat::BulletinA => file.bulletin_a(text, how),
            EopFormat::BulletinB => file.bulletin_b(text, how),
            EopFormat::Xml => file.xml(text, how),
            EopFormat::Csv => file.csv(text, how),
            EopFormat::Finals => finals(text, file.all.utc, file.all.conventions, name, file.all.versions, how).map(|days| file.whole_days(days, |mjd| mjd)),
            EopFormat::C04 => eop_c04::days(text, file.all.utc, file.all.conventions, how).map(|days| file.whole_days(days, |mjd| Date { month: 12, day: 31, ..Date::from_mjd(mjd) }.mjd())),
        };
        if read.is_err() { self.days.truncate(start); }
        read
    }

    pub fn len(&self) -> usize { self.days.len() }

    /// Forgets the days after the first `n`.
    pub fn truncate(&mut self, n: usize) { self.days.truncate(n); }

    /// The last published values of each day.
    pub fn finish(mut self, tides: bool) -> Outcome<Eop> {
        self.days.sort_by_key(|p| p.entry.date);
        let mut wrong = None;
        self.days.dedup_by(|next, day| day.entry.date == next.entry.date && { if day.mjd != next.mjd { wrong.get_or_insert([day.mjd, next.mjd]); } day.merge(next); true });
        if let Some([a, b]) = wrong { return Err(Error::new(Orekit::IncompatibleEarthOrientationParameters, [a, b].map(|d| Date::from_mjd(d).to_string().into()))); }
        Eop::new(self.days.into_iter().map(|p| p.entry).collect(), self.conventions, tides)
    }
}

struct File<'a, 'b> { name: Rc<str>, text: &'b str, all: &'b mut Days<'a> }

impl File<'_, '_> {
    /// A day without any values.
    fn day(&self, date: Date, itrf: ItrfVersion) -> EopEntry {
        let midnight = DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO };
        let none = f64::NAN;
        EopEntry { date: Scale::Utc(self.all.utc).to_epoch(&midnight), ut1_utc: none, lod: none, x: none, y: none, x_rate: none, y_rate: none, dx: none, dy: none, dd_psi: none, dd_epsilon: none, itrf, kind: EopKind::Unknown }
    }

    fn origin(&self, published: i32) -> Origin { (published, self.name.clone()) }

    /// Adds days with all values, given the day of publication for each.
    fn whole_days(&mut self, days: Vec<EopEntry>, published: impl Fn(i32) -> i32) {
        for entry in days {
            let mjd = Scale::Utc(self.all.utc).to_date_time(entry.date).date.mjd();
            let origin = self.origin(published(mjd));
            self.all.days.push(Values { mjd, from: [origin.clone(), origin.clone(), origin], entry });
        }
    }

    /// Adds a day with offsets of the celestial pole, or else corrections of the nutation.
    fn add(&mut self, mjd: i32, published: i32, mut entry: EopEntry, group: Group, [a, b]: [f64; 2]) {
        if group == Group::Offsets {
            (entry.dx, entry.dy) = (a, b);
            [entry.dd_psi, entry.dd_epsilon] = self.all.conventions.to_nutation_offsets(entry.date, [a, b]);
        } else {
            (entry.dd_psi, entry.dd_epsilon) = (a, b);
            [entry.dx, entry.dy] = self.all.conventions.to_pole_offsets(entry.date, [a, b]);
        }
        let origin = self.origin(published);
        self.all.days.push(Values { mjd, entry, from: [origin.clone(), origin.clone(), origin] });
    }
}

/// Tables of a Bulletin A by their titles, and whether an uncertainty follows each value.
const TABLES: [(&str, Group, bool); 7] = [
    ("COMBINED EARTH ORIENTATION PARAMETERS:", Group::Pole, true), ("IERS Final Values", Group::Pole, false), ("PREDICTIONS:", Group::Pole, false),
    ("NEOS Celestial Pole Offset Series", Group::Nutation, true), ("IERS Celestial Pole Offset Final Series", Group::Nutation, false),
    ("IAU2000A Celestial Pole Offset Series", Group::Offsets, true), ("IAU2000A Celestial Pole Offset Final Series", Group::Offsets, false),
];

const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];

/// Lines of a table, which begin with some parts, then the modified Julian day and `n` numbers.
fn numbers(start: impl IntoIterator<Item = Part>, n: usize) -> Vec<Part> {
    start.into_iter().chain([Blanks(1), Digits(5, 5)]).chain((0..n).flat_map(|_| [Blanks(1), Real])).chain([Blanks(0)]).collect()
}

/// Lines with year, month and day, the modified Julian day, and `n` numbers. There are blanks in front if `indented`.
fn with_date(indented: bool, n: usize) -> Vec<Part> { numbers([Blanks(indented as usize), Whole, Blanks(0), Whole, Blanks(0), Whole], n) }

/// Those of a Bulletin A.
pub(crate) fn dated(n: usize) -> Vec<Part> { with_date(true, n) }

/// Java has an exception of its own for a whole number that it cannot read, which ends the search for files.
fn whole(text: &str, n: usize, how: &mut Reading) -> Outcome<i32> { text.parse().map_err(|_| how.stop(Error::unchecked(format!("line {n}: {text} for a whole number")))) }

/// For a day that has this modified Julian day in the file, but another date.
#[cold]
fn inconsistent([year, month, day]: [i32; 3], mjd: i32, how: &mut Reading) -> Error { how.wrong(Error::new(Orekit::InconsistentDatesInIersFile, [Of::File, year.into(), month.into(), day.into(), mjd.into()])) }

fn values(words: &[&str]) -> Vec<f64> { words.iter().map(|w| w.parse().unwrap_or(f64::NAN)).collect() }

/// Date, modified Julian day and values of a line that matches a pattern of [`with_date`].
fn date_and_day(pattern: &[Part], line: &str, n: usize, how: &mut Reading) -> Outcome<Option<([i32; 3], i32, Vec<f64>)>> {
    let Some(words) = matched(pattern, line) else { return Ok(None) };
    if glued(&words[..3]) { how.lost(n, format!("the parts of a date are not separated: {line}"))?; }
    let mut date = [0; 4];
    for (d, w) in date.iter_mut().zip(&words) { *d = whole(w, n, how)?; }
    let [year, month, day, mjd] = date;
    Ok(Some(([year, month, day], mjd, values(&words[4..]))))
}

/// Day and values of a line of a Bulletin A, whose date has the last digits of the year.
pub(crate) fn row(pattern: &[Part], line: &str, n: usize, how: &mut Reading) -> Outcome<Option<(i32, Vec<f64>)>> {
    let Some((date, mjd, values)) = date_and_day(pattern, line, n, how)? else { return Ok(None) };
    let Date { year, month, day } = Date::from_mjd(mjd);
    if (year % 100, month, day) != (date[0] % 100, date[1], date[2]) { return Err(inconsistent(date, mjd, how)); }
    Ok(Some((mjd, values)))
}

impl File<'_, '_> {
    fn bulletin_a(&mut self, text: &str, how: &mut Reading) -> Outcome {
        let (mut lines, mut published, mut seen) = ((1..).zip(Lines(text)), false, [false; 7]);
        while let Some((n, line)) = lines.next() {
            if !published && is_bulletin_a(line) { published = true; self.publication(&mut lines, how)?; }
            let Some(k) = table(line).filter(|&k| !seen[k]) else { continue };
            seen[k] = true;
            // the date is that of the file before, if there is one
            if !published { how.lost(n, "a table comes before the date of publication")?; }
            self.table(&mut lines, k, &seen, how)?;
        }
        let [rapid, _, predicted, nutation, nutation_final, offsets, offsets_final] = seen;
        if rapid && predicted && nutation == offsets && nutation_final == offsets_final { Ok(()) } else { Err(Error::new(Orekit::NotASupportedIersDataFile, [Of::File])) }
    }

    fn table(&mut self, lines: &mut Rows, k: usize, seen: &[bool; 7], how: &mut Reading) -> Outcome {
        let (_, group, uncertain) = TABLES[k];
        let step = 1 + uncertain as usize;
        let pattern = if group == Group::Pole { dated(3 * step) } else { numbers([], 2 * step) };
        let start = self.all.days.len();
        for (n, line) in lines {
            let row = if group == Group::Pole { row(&pattern, line, n, how)? } else { matched(&pattern, line).and_then(|words| Some((words[0].parse().ok()?, values(&words[1..])))) };
            let Some((mjd, values)) = row else {
                if self.all.days.len() == start { continue; }
                // Orekit skips that table
                if table(line).is_some_and(|k| !seen[k]) { how.lost(n, "there is no line between two tables")?; }
                return Ok(());
            };
            let mut entry = self.day(Date::from_mjd(mjd), self.all.versions.of_file(&self.name)(mjd));
            entry.kind = [EopKind::Rapid, EopKind::Final, EopKind::Predicted, EopKind::Rapid, EopKind::Final, EopKind::Rapid, EopKind::Final][k];
            // Orekit's value for days without offsets
            if group == Group::Pole { (entry.dx, entry.dy, entry.dd_psi, entry.dd_epsilon) = (0.0, 0.0, 0.0, 0.0); }
            let mut from = [0; 3].map(|_| self.all.nowhere.clone());
            from[group as usize] = self.all.published.clone();
            let v = |i: usize| values[i * step];
            match group {
                Group::Pole => (entry.x, entry.y, entry.ut1_utc) = (ARC_SECOND * v(0), ARC_SECOND * v(1), v(2)),
                Group::Nutation => (entry.dd_psi, entry.dd_epsilon) = (MILLI * ARC_SECOND * v(0), MILLI * ARC_SECOND * v(1)),
                Group::Offsets => (entry.dx, entry.dy) = (MILLI * ARC_SECOND * v(0), MILLI * ARC_SECOND * v(1)),
            }
            self.all.days.push(Values { mjd, entry, from });
        }
        if self.all.days.len() == start { Err(self.end()) } else { Ok(()) }
    }

    /// Finds the date of publication of a Bulletin A, and checks that volume and number belong to it.
    fn publication(&mut self, lines: &mut Rows, how: &mut Reading) -> Outcome {
        const ANY: usize = usize::MAX;
        let pattern = [Blanks(1), Whole, Blanks(1), Letters(1, ANY), Blanks(0), Whole, Blanks(0), Text("Vol."), Blanks(1), Letters(1, ANY), Blanks(0), Text("No."), Blanks(0), Whole, Blanks(0)];
        let Some((n, words)) = lines.find_map(|(n, line)| Some((n, matched(&pattern, line)?))) else { return Ok(()) };
        let (year, month) = (whole(words[2], n, how)?, parse_month(words[1]).map_err(|e| how.stop(e))?);
        let date = Date::new(year, month, whole(words[0], n, how)?).map_err(|e| how.stop(e))?;
        self.all.published = self.origin(date.mjd());
        let wrong = || Error::new(Orekit::UnexpectedDataAtLineInFile, [n.into(), Of::File]);
        if roman(&words[3].to_ascii_uppercase()).map_err(|e| how.stop(e))? != year.wrapping_sub(1987) { return Err(how.wrong(wrong())); }
        let (number, week) = (whole(words[4], n, how)?, date.week());
        let shifted = Date::new(year, 1, 1).is_ok_and(|d| d.day_of_week() == 4) && number == week - 1 || week == 1 && number == 53;
        if number == week || shifted { Ok(()) } else { Err(how.wrong(wrong())) }
    }
}

fn table(line: &str) -> Option<usize> {
    let title = line.starts_with(BLANK).then(|| line.trim_matches(BLANK))?;
    TABLES.iter().position(|t| t.0 == title)
}

fn is_bulletin_a(line: &str) -> bool {
    let title = line.trim_matches(BLANK).strip_prefix('*').and_then(|t| t.strip_suffix('*'));
    line.starts_with(BLANK) && title.is_some_and(|t| t.trim_matches(' ') == "I E R S   B U L L E T I N - A")
}

/// The value of a Roman numeral. As in Java, each letter may follow itself as often as it likes.
fn roman(text: &str) -> Outcome<i32> {
    let (mut rest, mut value) = (text, 0);
    for (one, letters) in [(1000, "M"), (900, "CM"), (500, "D"), (400, "CD"), (100, "C"), (90, "XC"), (50, "L"), (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")] {
        while let Some(after) = rest.strip_prefix(letters) {
            (rest, value) = (after, value + one);
            if letters.len() > 1 { break; }
        }
    }
    if !rest.is_empty() || text.is_empty() { return Err(Error::new(Hipparchus::InvalidRomanNumeral, [text.into()])); }
    if value < 4000 { Ok(value) } else { Err(Error::new(Hipparchus::RomanNumeralRange, [value.into()])) }
}

/// What follows the number of a section and " - ", if it begins with three words in capitals.
fn section(line: &str, number: char) -> Option<&str> {
    let title = line.starts_with(' ').then(|| line.trim_start_matches(' ').strip_prefix(number)?.strip_prefix(" - "))??;
    let (first, rest) = title.split_once(' ')?;
    let (second, third) = rest.split_once(' ')?;
    let capitals = |w: &str| !w.is_empty() && w.bytes().all(|c| c.is_ascii_uppercase());
    (capitals(first) && capitals(second) && third.starts_with(|c: char| c.is_ascii_uppercase())).then_some(title)
}

fn title(line: &str) -> &str { if line.starts_with(BLANK) { line.trim_start_matches(BLANK) } else { "" } }

fn starts_final_values(line: &str) -> bool { ["Final values", "Final Bulletin B values"].iter().any(|t| title(line).starts_with(t)) }

fn ends_final_values(line: &str) -> bool { title(line).starts_with("Preliminary extension") }

impl File<'_, '_> {
    /// The error of a file that ends too early.
    #[cold]
    fn end(&self) -> Error { unexpected_end(Lines(self.text).count()) }

    /// Skips lines up to the first that `find` accepts.
    fn seek<'l, T>(&self, lines: &mut Rows<'l>, mut find: impl FnMut(&'l str) -> Option<T>) -> Outcome<(usize, T)> { lines.find_map(|(n, line)| Some((n, find(line)?))).ok_or_else(|| self.end()) }

    fn bulletin_b(&mut self, text: &str, how: &mut Reading) -> Outcome {
        let mut lines = (1..).zip(Lines(text));
        let date = [Blanks(0), Digits(1, 2), Text(" "), Letters(3, 9), Text(" "), Digits(4, 4)];
        let (_, words) = self.seek(&mut lines, |line| matched(&date, line.trim_end_matches(' ')))?;
        let (day, name, year) = (words[0], words[1], words[2]);
        let published = parse_month(&name[..3]).and_then(|month| Date::new(year.parse().unwrap_or(0), month, day.parse().unwrap_or(0))).map_err(|e| how.stop(e))?.mjd();
        let (_, old) = self.seek(&mut lines, |line| section(line, '1').map(|title| title.starts_with("EARTH ")))?;
        if old { self.smoothed(&mut lines, published, how) } else { self.final_values(&mut lines, published, how) }
    }

    /// The layout with names of months: the first section only tells which days of the second one are final.
    fn smoothed(&mut self, lines: &mut Rows, published: i32, how: &mut Reading) -> Outcome {
        let pattern = |n| numbers([Blanks(1), Word(&MONTHS), Blanks(0), Whole], n);
        let read = |pattern: &[Part], line: &str| matched(pattern, line).and_then(|words| Some((words[2].parse::<i32>().ok()?, values(&words[3..]))));
        self.seek(lines, |l| starts_final_values(l).then_some(()))?;
        let (of_first, of_second) = (pattern(6), pattern(7));
        let mut days: Option<(i32, i32)> = None;
        let end = loop {
            let (n, l) = lines.next().ok_or_else(|| self.end())?;
            if let Some((mjd, _)) = read(&of_first, l) { days = Some(days.map_or((mjd, mjd), |(a, b)| (a.min(mjd), b.max(mjd)))); }
            else if ends_final_values(l) && !starts_final_values(l) { break n; }
        };
        if days.is_none() { how.lost(end, "there are no final values")?; }
        let (n, offsets) = self.seek(lines, |l| {
            let title = section(l, '2').filter(|t| t.starts_with("SMOOTHED "))?;
            let (nutation, offsets) = (title.rfind("DPSI, DEPSILON"), title.rfind("dX, dY"));
            nutation.max(offsets).map(|_| offsets > nutation)
        })?;
        let Some((first, last)) = days else { return Ok(()) };
        let versions = self.all.versions;
        let name = self.name.clone();
        let mut itrf = versions.of_file(&name);
        let mut at = n;
        for (n, l) in lines {
            at = n;
            let Some((mjd, v)) = read(&of_second, l).filter(|r| r.0 >= first) else { continue };
            let entry = EopEntry { x: v[0] * ARC_SECOND, y: v[1] * ARC_SECOND, ut1_utc: v[2], lod: MILLI * v[4], kind: EopKind::Final, ..self.day(Date::from_mjd(mjd), itrf(mjd)) };
            self.add(mjd, published, entry, if offsets { Group::Offsets } else { Group::Nutation }, [v[5], v[6]].map(|v| MILLI * ARC_SECOND * v));
            if mjd >= last { how.enough(); return Ok(()); }
        }
        how.lost(at, "final values are missing")
    }

    /// The layout since 2010: the length of day comes in a table of its own.
    fn final_values(&mut self, lines: &mut Rows, published: i32, how: &mut Reading) -> Outcome {
        self.seek(lines, |l| starts_final_values(l).then_some(()))?;
        let (pattern, mut at) = (with_date(false, 10), 0);
        let mut days = BTreeMap::new();
        for (n, l) in lines.by_ref() {
            at = n;
            if let Some((date, mjd, values)) = date_and_day(&pattern, l, n, how)? {
                let known = Date::new(date[0], date[1], date[2]).map_err(|e| how.stop(e))?;
                if known.mjd() != mjd { return Err(inconsistent(date, mjd, how)); }
                days.insert(mjd, (values, f64::NAN));
            } else if ends_final_values(l) { break; }
        }
        if days.is_empty() { how.lost(at, "there are no final values")?; }
        self.seek(lines, |l| section(l, '3').map(|_| ()))?;
        let Some((&first, &last)) = days.keys().next().zip(days.keys().last()) else { return Ok(()) };
        let pattern = with_date(false, 4);
        for (n, l) in lines {
            let Some(words) = matched(&pattern, l) else { continue };
            let (mjd, v) = (words[3].parse().unwrap_or(0), values(&words[4..5]));
            if mjd < first { continue; }
            if glued(&words[..3]) { how.lost(n, format!("the parts of a date are not separated: {l}"))?; }
            days.get_mut(&mjd).ok_or_else(|| how.wrong(no_values()))?.1 = MILLI * v[0];
            if mjd >= last { how.enough(); break; }
        }
        let (versions, name) = (self.all.versions, self.name.clone());
        let mut itrf = versions.of_file(&name);
        for (mjd, (v, lod)) in days {
            let mas = |v: f64| MILLI * ARC_SECOND * v;
            let entry = EopEntry { x: mas(v[0]), y: mas(v[1]), ut1_utc: MILLI * v[2], lod, kind: EopKind::Final, ..self.day(Date::from_mjd(mjd), itrf(mjd)) };
            let offsets = [mas(v[3]), mas(v[4])];
            if (entry.ut1_utc + lod + entry.x + entry.y + offsets[0] + offsets[1]).is_nan() { return Err(no_values()); }
            self.add(mjd, published, entry, Group::Offsets, offsets);
        }
        Ok(())
    }
}

/// For a day of a Bulletin B that is only in one of its tables.
#[cold]
fn no_values() -> Error { Error::new(Orekit::UnexpectedFileFormatErrorForLoader, [Of::File, "BulletinBFilesLoader".into()]) }

/// Units of the XML and CSV files, in the order of `NAMES`.
const NAMES: [&str; 9] = ["LOD", "X", "Y", "x_rate", "y_rate", "dPsi", "dEpsilon", "dX", "dY"];
const UNITS: [f64; 9] = [MILLI, ARC_SECOND, ARC_SECOND, ARC_SECOND * (1.0 / JULIAN_DAY), ARC_SECOND * (1.0 / JULIAN_DAY), MILLI * ARC_SECOND, MILLI * ARC_SECOND, MILLI * ARC_SECOND, MILLI * ARC_SECOND];

const WORDS: [&str; 4] = ["sec", "msec", "arcsec", "marcsec"];

/// The unit that a value of an XML file must have. Orekit does not look at the units that files name.
fn unit(name: &str) -> Option<&'static str> {
    match name { "UT1-UTC" => Some("sec"), "LOD" => Some("msec"), "X" | "Y" | "x_rate" | "y_rate" => Some("arcsec"), "dPsi" | "dEpsilon" | "dX" | "dY" => Some("marcsec"), _ => None }
}

/// What was read of a day in an XML file. The date is that of the file, and `at` the one that it had when its number came.
struct Day { date: Option<Date>, at: Option<Date>, mjd: i32, ut1_utc: f64, values: [f64; 9], started: bool }

impl Day {
    const NEW: Self = Self { date: None, at: None, mjd: -1, ut1_utc: f64::NAN, values: [f64::NAN; 9], started: true };
    /// Before the first day begins, Orekit has zeros.
    const NOTHING: Self = Self { date: None, at: None, mjd: 0, ut1_utc: 0.0, values: [0.0; 9], started: false };
}

#[derive(Clone, Copy, PartialEq)]
enum Content { Unknown, Daily, Final }

impl File<'_, '_> {
    fn xml(&mut self, text: &str, how: &mut Reading) -> Outcome {
        let mut reader = Reader::new(text)?;
        // values of Bulletin A do not replace those that are there already
        let (mut content, mut rapid, mut day, mut buffer, mut misread) = (Content::Unknown, false, Day::NOTHING, String::new(), Vec::new());
        let (versions, file) = (self.all.versions, self.name.clone());
        let mut itrf = versions.of_file(&file);
        while let Some(event) = reader.next()? {
            match event {
                Event::Text(t) => buffer += &t,
                Event::Start { name, attributes } => {
                    buffer.clear();
                    let attribute = |key| attributes.iter().find(|a| a.0 == key).map(|a| a.1.as_str());
                    if content == Content::Unknown {
                        let product = attribute("product").unwrap_or("");
                        content = match name {
                            "timeSeries" => Content::Daily,
                            "Finals" => Content::Final,
                            "data" if product.starts_with("BulletinA") => { rapid = true; Content::Daily }
                            "data" if product.starts_with("BulletinB") || product.starts_with("EOP") && product.ends_with("C04") => Content::Daily,
                            _ => Content::Unknown,
                        };
                    }
                    match (content, name) {
                        (Content::Daily, "timeSeries") | (Content::Final, "EOPSet") => (day, rapid) = (Day::NEW, false),
                        (Content::Daily, "pole" | "UT" | "nutation") => if let Some(source) = attribute("source") { rapid = source == "BulletinA"; },
                        (Content::Final, "bulletinA") => rapid = true,
                        _ => {}
                    }
                }
                Event::End(name) => {
                    if WORDS.contains(&buffer.as_str()) && unit(name).is_some_and(|u| u != buffer) && !misread.contains(&name) {
                        misread.push(name);
                        how.lost(reader.line(), format!("{name} in {buffer}, which Orekit misreads"))?;
                    }
                    match (content, name) {
                        (Content::Unknown, _) => {}
                        (Content::Daily, "dataEOP") | (Content::Final, "EOPSet") => self.end_day(&day, content == Content::Final, &mut itrf, &reader, how)?,
                        (Content::Daily, "pole" | "UT" | "nutation") | (Content::Final, "bulletinA") => rapid = false,
                        _ if buffer.is_empty() => {}
                        (Content::Final, "date") if buffer.trim_end_matches('-').split('-').count() != 3 => how.lost(reader.line(), "a date that is not one")?,
                        _ => day.set(name, &buffer, content == Content::Final, rapid).map_err(|e| how.stop(e))?,
                    }
                }
            }
        }
        Ok(())
    }

    fn end_day(&mut self, day: &Day, with_rates: bool, itrf: &mut impl FnMut(i32) -> ItrfVersion, reader: &Reader, how: &mut Reading) -> Outcome {
        let date = day.date.ok_or_else(|| how.stop(no_date()))?;
        if date.mjd() != day.mjd { return Err(inconsistent([date.year, date.month, date.day], day.mjd, how)); }
        let [lod, x, y, x_rate, y_rate, dd_psi, dd_epsilon, dx, dy] = day.values;
        if day.ut1_utc.is_nan() || x.is_nan() || y.is_nan() { return Ok(()); }
        let at = day.at.ok_or_else(|| how.stop(no_date()))?;
        if at != date { how.lost(reader.line(), "the number of the day comes before its date")?; }
        if !day.started { how.lost(reader.line(), "a day outside of a time series")?; }
        // Orekit does not use the rates of daily files
        let [x_rate, y_rate] = if with_rates { [x_rate, y_rate] } else { [f64::NAN; 2] };
        let entry = EopEntry { ut1_utc: day.ut1_utc, lod, x, y, x_rate, y_rate, ..self.day(at, itrf(day.mjd)) };
        let (group, offsets) = if dd_psi.is_nan() { (Group::Offsets, [dx, dy]) } else { (Group::Nutation, [dd_psi, dd_epsilon]) };
        self.add(day.mjd, day.mjd, entry, group, offsets);
        Ok(())
    }
}

#[cold]
fn no_date() -> Error { Error::unchecked("a day without a date") }

impl Day {
    /// Takes the text of an element.
    fn set(&mut self, name: &str, text: &str, finals: bool, rapid: bool) -> Outcome {
        let whole = |text: &str| text.parse::<i32>().map_err(|_| Error::unchecked(format!("{text} for a whole number in {name}")));
        let date = self.date.ok_or_else(no_date);
        match name {
            "dateYear" if !finals => self.date = Some(Date::new(whole(text)?, 1, 1)?),
            "dateMonth" if !finals => self.date = Some(Date::new(date?.year, whole(text)?, 1)?),
            "dateDay" if !finals => { let Date { year, month, .. } = date?; self.date = Some(Date::new(year, month, whole(text)?)?); }
            "date" if finals => {
                let mut parts = text.split('-').map(whole);
                let mut next = || parts.next().unwrap_or_else(|| whole(""));
                self.date = Some(Date::new(next()?, next()?, next()?)?);
            }
            "MJD" => (self.mjd, self.at) = (whole(text)?, Some(date?)),
            _ => {
                let (place, unit) = match NAMES.iter().position(|n| *n == name) {
                    Some(k) => (&mut self.values[k], UNITS[k]),
                    None if name == if finals { "UT1_UTC" } else { "UT1-UTC" } => (&mut self.ut1_utc, 1.0),
                    None => return Ok(()),
                };
                if !rapid || place.is_nan() { *place = as_java(text).ok_or_else(|| Error::unchecked(format!("{text} for a number in {name}")))? * unit; }
            }
        }
        Ok(())
    }
}

impl File<'_, '_> {
    /// Orekit takes all values in seconds and arcseconds, although Bulletins A and B have thousandths of them.
    fn csv(&mut self, text: &str, how: &mut Reading) -> Outcome {
        let mut lines = (1..).zip(Lines(text));
        let nothing = || Error::new(Orekit::NotASupportedIersDataFile, [Of::File]);
        let first = lines.next().ok_or_else(nothing)?.1;
        let header: Vec<&str> = first.split(';').collect();
        let column = |name: &str| header.iter().rposition(|h| *h == name);
        let mut need = |name: &str| column(name).ok_or_else(|| how.error(1, first));
        let days = [need("Year")?, need("Month")?, need("Day")?, need("MJD")?];
        let columns = [need("x_pole")?, need("y_pole")?, need("UT1-UTC")?, need("LOD")?].map(Some);
        let (group, a, b) = if column("dX").is_some() { (Group::Offsets, "dX", "dY") } else { (Group::Nutation, "dPsi", "dEpsilon") };
        let mut offsets = [column(a), column(b)];
        if offsets.contains(&None) {
            // Orekit needs a pair, but then takes dX if it is there
            if column("dPsi").and(column("dEpsilon")).is_none() { need(a)?; need(b)?; }
            how.lost(1, "there is no column dY")?;
            offsets[1] = None;
        }
        let rates = [column("x_rate"), column("y_rate")];
        let (versions, file) = (self.all.versions, self.name.clone());
        let mut itrf = versions.of_file(&file);
        let (start, mut misread) = (self.all.days.len(), false);
        for (n, line) in lines {
            let fields: Vec<&str> = line.split(';').collect();
            let field = |i: usize| fields.get(i).copied().unwrap_or("");
            let mut part = |i: usize| whole(field(days[i]), n, how);
            let date = [part(0)?, part(1)?, part(2)?];
            let known = Date::new(date[0], date[1], date[2]).map_err(|e| how.stop(e))?;
            let mjd = whole(field(days[3]), n, how)?;
            if known.mjd() != mjd { return Err(inconsistent(date, mjd, how)); }
            let mut number = |i: Option<usize>, unit: f64| match i.map_or("", field) { "" => Ok(f64::NAN), t => as_java(t).map(|v| v * unit).ok_or_else(|| how.stop(Error::unchecked(format!("line {n}: {t} for a number")))) };
            let entry = EopEntry {
                x: number(columns[0], ARC_SECOND)?, y: number(columns[1], ARC_SECOND)?, ut1_utc: number(columns[2], 1.0)?, lod: number(columns[3], 1.0)?,
                x_rate: number(rates[0], ARC_SECOND * (1.0 / JULIAN_DAY))?, y_rate: number(rates[1], ARC_SECOND * (1.0 / JULIAN_DAY))?, ..self.day(known, itrf(mjd))
            };
            let offsets = [number(offsets[0], ARC_SECOND)?, number(offsets[1], ARC_SECOND)?];
            let large = entry.ut1_utc.abs() > 1.0 || group == Group::Offsets && offsets.iter().any(|o| o.abs() > 0.01 * ARC_SECOND);
            if large && !std::mem::replace(&mut misread, true) { how.lost(n, "values in thousandths of a second")?; }
            self.add(mjd, mjd, entry, group, offsets);
        }
        if self.all.days.len() == start { Err(nothing()) } else { Ok(()) }
    }
}
