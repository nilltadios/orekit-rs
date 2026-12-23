//! Earth orientation from Bulletins A and B of the IERS, and from its files in XML and CSV.
use super::conventions::{Conventions, ARC_SECOND};
use super::eop::{finals, Eop, EopEntry};
use super::eop_c04;
use super::realizations::{ItrfVersion, ItrfVersions};
use crate::ccsds::{Event, Reader};
use crate::gnss::sinex::Sinex;
use crate::time::{Date, DateTime, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::collections::BTreeMap;

const MILLI: f64 = 1.0e-3;
const BLANK: [char; 2] = [' ', '\t'];
const MONTHS: [&str; 12] = ["JANUARY", "FEBRUARY", "MARCH", "APRIL", "MAY", "JUNE", "JULY", "AUGUST", "SEPTEMBER", "OCTOBER", "NOVEMBER", "DECEMBER"];

type Outcome<T = ()> = Result<T, String>;
type Lines<'a> = std::str::Lines<'a>;

/// Files of the IERS. `Finals` are those for [`Eop::parse_finals`] and `C04` those for [`Eop::parse_c04`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EopFormat { BulletinA, BulletinB, Xml, Csv, Finals, C04 }

/// Day of publication and file name. Where files have values for the same day, those of the greatest origin are used.
type Origin<'a> = (i32, &'a str);
/// Orekit gives this origin to what a line does not have. It competes with real ones only where both have no value.
const NOWHERE: Origin = (0, "dummy");

/// What a file says about a day, NaN where it says nothing, and the origins of three groups of values.
struct Part<'a> { entry: EopEntry, from: [Origin<'a>; 3] }

/// Pole, UT1 and length of day; then corrections of the nutation; then offsets of the celestial pole.
#[derive(Clone, Copy, PartialEq)]
enum Group { Pole, Nutation, Offsets }

impl Part<'_> {
    /// Adds what another file says about the same day.
    fn merge(&mut self, other: &Self) {
        let newest = [0, 1, 2].map(|k| self.from[k] >= other.from[k]);
        let (a, b) = (&mut self.entry, &other.entry);
        if !newest[0] { a.itrf = b.itrf; }
        for (k, a, b) in [
            (0, &mut a.ut1_utc, b.ut1_utc), (0, &mut a.lod, b.lod), (0, &mut a.x, b.x), (0, &mut a.y, b.y), (0, &mut a.x_rate, b.x_rate), (0, &mut a.y_rate, b.y_rate),
            (1, &mut a.dd_psi, b.dd_psi), (1, &mut a.dd_epsilon, b.dd_epsilon), (2, &mut a.dx, b.dx), (2, &mut a.dy, b.dy),
        ] { if a.is_nan() || !b.is_nan() && !newest[k] { *a = b; } }
        for k in 0..3 { self.from[k] = self.from[k].max(other.from[k]); }
    }
}

impl Eop {
    /// Reads files, given by format, name and text, in any order. The name decides which lines of `versions` apply.
    pub fn parse_files<'a>(files: impl IntoIterator<Item = (EopFormat, &'a str, &'a str)>, utc: &Utc, conventions: Conventions, tides: bool, versions: &ItrfVersions) -> Outcome<Self> {
        let mut parts = Vec::new();
        for (format, name, text) in files {
            let mut file = File { name, utc, conventions, versions, parts: &mut parts };
            match format {
                EopFormat::BulletinA => file.bulletin_a(text),
                EopFormat::BulletinB => file.bulletin_b(text),
                EopFormat::Xml => file.xml(text),
                EopFormat::Csv => file.csv(text),
                EopFormat::Finals => finals(text, utc, conventions, name, versions).map(|days| file.whole_days(days, |mjd| mjd)),
                EopFormat::C04 => eop_c04::days(text, utc, conventions).map(|days| file.whole_days(days, |mjd| Date { month: 12, day: 31, ..Date::from_mjd(mjd) }.mjd())),
            }.map_err(|e| format!("{name}: {e}"))?;
        }
        parts.sort_by_key(|p| p.entry.date);
        parts.dedup_by(|next, day| day.entry.date == next.entry.date && { day.merge(next); true });
        Self::new(parts.into_iter().map(|p| p.entry).collect(), conventions, tides)
    }

    /// From the estimates in a SINEX file, for the time that the file covers. As in Orekit, the values of the first estimate are used again in the first and in the last
    /// five seconds of that time, so those of the last one do not hold until its end. An estimate for one of these seconds is kept. The rates of the pole are zero, and so are corrections of the nutation that the file does not have.
    pub fn from_sinex(file: &Sinex, conventions: Conventions, tides: bool, itrf: ItrfVersion) -> Outcome<Self> {
        let mut found: Vec<_> = file.orientation.iter().collect();
        found.sort_by_key(|o| o.date);
        let first = *found.first().ok_or("the file has no Earth orientation")?;
        let (start, end) = file.header.start.zip(file.header.end).filter(|h| h.1.is_finite()).ok_or("the file does not say what time it covers")?;
        let near = |i: i64| [start.shifted_exact(TimeOffset::new(i, 0)), end.shifted_exact(if i == 0 { TimeOffset::new(0, -1) } else { TimeOffset::new(-i, 0) })];
        let ends = (0..5).flat_map(near).map(|date| (date, first.values));
        let mut entries = found.iter().map(|o| (o.date, o.values)).chain(ends).map(|(date, values)| {
            let [x, y, lod, ut1_utc, ..] = values;
            if [x, y, lod, ut1_utc].iter().any(|v| v.is_nan()) { return Err("the pole, the length of day or UT1-UTC is missing".to_string()); }
            let [.., psi, epsilon, dx, dy] = values.map(|v| if v.is_nan() { 0.0 } else { v });
            let [pole_x, pole_y] = if dx != 0.0 && dy != 0.0 { [dx, dy] } else { conventions.to_pole_offsets(date, [psi, epsilon]) };
            let [dd_psi, dd_epsilon] = if psi != 0.0 && epsilon != 0.0 { [psi, epsilon] } else { conventions.to_nutation_offsets(date, [dx, dy]) };
            Ok(EopEntry { date, ut1_utc, lod, x, y, x_rate: 0.0, y_rate: 0.0, dx: pole_x, dy: pole_y, dd_psi, dd_epsilon, itrf })
        }).collect::<Outcome<Vec<_>>>()?;
        entries.sort_by_key(|e| e.date);
        entries.dedup_by_key(|e| e.date);
        Self::new(entries, conventions, tides)
    }
}

struct File<'a, 'b> { name: &'a str, utc: &'b Utc, conventions: Conventions, versions: &'b ItrfVersions, parts: &'b mut Vec<Part<'a>> }

impl File<'_, '_> {
    /// A day without any values.
    fn day(&self, mjd: i32, itrf: ItrfVersion) -> EopEntry {
        let midnight = DateTime { date: Date::from_mjd(mjd), hour: 0, minute: 0, second: TimeOffset::ZERO };
        let none = f64::NAN;
        EopEntry { date: Scale::Utc(self.utc).to_epoch(&midnight), ut1_utc: none, lod: none, x: none, y: none, x_rate: none, y_rate: none, dx: none, dy: none, dd_psi: none, dd_epsilon: none, itrf }
    }

    fn versions(&self) -> impl FnMut(i32) -> ItrfVersion { self.versions.of_file(self.name) }

    /// Adds days with all values, given the day of publication for each.
    fn whole_days(&mut self, days: Vec<EopEntry>, published: impl Fn(i32) -> i32) {
        let origin = |e: &EopEntry| (published(Scale::Utc(self.utc).to_date_time(e.date).date.mjd()), self.name);
        self.parts.extend(days.into_iter().map(|entry| Part { from: [origin(&entry); 3], entry }));
    }

    /// Adds a day with offsets of the celestial pole, or else corrections of the nutation.
    fn add(&mut self, published: i32, mut entry: EopEntry, group: Group, [a, b]: [f64; 2]) {
        if group == Group::Offsets {
            (entry.dx, entry.dy) = (a, b);
            [entry.dd_psi, entry.dd_epsilon] = self.conventions.to_nutation_offsets(entry.date, [a, b]);
        } else {
            (entry.dd_psi, entry.dd_epsilon) = (a, b);
            [entry.dx, entry.dy] = self.conventions.to_pole_offsets(entry.date, [a, b]);
        }
        self.parts.push(Part { entry, from: [(published, self.name); 3] });
    }
}

/// Tables of a Bulletin A by their titles, and whether an uncertainty follows each value.
const TABLES: [(&str, Group, bool); 7] = [
    ("COMBINED EARTH ORIENTATION PARAMETERS:", Group::Pole, true), ("IERS Final Values", Group::Pole, false), ("PREDICTIONS:", Group::Pole, false),
    ("NEOS Celestial Pole Offset Series", Group::Nutation, true), ("IERS Celestial Pole Offset Final Series", Group::Nutation, false),
    ("IAU2000A Celestial Pole Offset Series", Group::Offsets, true), ("IAU2000A Celestial Pole Offset Final Series", Group::Offsets, false),
];

impl File<'_, '_> {
    fn bulletin_a(&mut self, text: &str) -> Outcome {
        let (mut lines, mut published, mut seen) = (text.lines(), None, [false; 7]);
        while let Some(line) = lines.next() {
            if published.is_none() && is_bulletin_a(line) { published = Some(publication(&mut lines)?); }
            let Some(k) = table(line).filter(|&k| !seen[k]) else { continue };
            seen[k] = true;
            self.table(&mut lines, k, published.ok_or("a table comes before the date of publication")?)?;
        }
        let [rapid, _, predicted, nutation, nutation_final, offsets, offsets_final] = seen;
        if rapid && predicted && nutation == offsets && nutation_final == offsets_final { Ok(()) } else { Err("a table is missing".into()) }
    }

    fn table(&mut self, lines: &mut Lines, k: usize, published: i32) -> Outcome {
        let (_, group, uncertain) = TABLES[k];
        let (dated, step) = (group == Group::Pole, 1 + uncertain as usize);
        let start = self.parts.len();
        for line in lines {
            let row = if line.starts_with(BLANK) { row(line.trim_start_matches(BLANK), dated, if dated { 3 * step } else { 2 * step })? } else { None };
            let Some(Row { date, mjd, values }) = row else {
                if self.parts.len() == start { continue; }
                // Orekit would skip that table
                return if table(line).is_some() { Err("there is no line between two tables".into()) } else { Ok(()) };
            };
            let Date { year, month, day } = Date::from_mjd(mjd);
            if dated && (year % 100, month, day) != (date[0] % 100, date[1], date[2]) { return Err(format!("day {mjd} has the date {date:?}")); }
            let mut entry = self.day(mjd, self.versions()(mjd));
            // Orekit's value for days without offsets
            if group == Group::Pole { (entry.dx, entry.dy, entry.dd_psi, entry.dd_epsilon) = (0.0, 0.0, 0.0, 0.0); }
            let mut from = [NOWHERE; 3];
            from[group as usize] = (published, self.name);
            let v: Vec<f64> = values.iter().copied().step_by(step).collect();
            match group {
                Group::Pole => (entry.x, entry.y, entry.ut1_utc) = (ARC_SECOND * v[0], ARC_SECOND * v[1], v[2]),
                Group::Nutation => (entry.dd_psi, entry.dd_epsilon) = (MILLI * ARC_SECOND * v[0], MILLI * ARC_SECOND * v[1]),
                Group::Offsets => (entry.dx, entry.dy) = (MILLI * ARC_SECOND * v[0], MILLI * ARC_SECOND * v[1]),
            }
            self.parts.push(Part { entry, from });
        }
        if self.parts.len() == start { Err("the last table is empty".into()) } else { Ok(()) }
    }
}

/// A line of a table: maybe year, month and day; then the modified Julian day and some numbers.
pub(crate) struct Row { pub date: [i32; 3], pub mjd: i32, pub values: Vec<f64> }

/// Reads a line if it ends with a day and `n` numbers, and has whole numbers before them only if `dated`.
pub(crate) fn row(line: &str, dated: bool, n: usize) -> Outcome<Option<Row>> {
    let words: Vec<&str> = line.split(BLANK).filter(|w| !w.is_empty()).collect();
    let digits = |w: &str| !w.is_empty() && w.bytes().all(|c| c.is_ascii_digit());
    let whole = |w: &&str| digits(w.strip_prefix(['+', '-']).unwrap_or(w));
    let number = |w: &&str| w.bytes().all(|c| c.is_ascii_digit() || b"+-.eE".contains(&c)).then(|| w.parse::<f64>().ok()).flatten();
    let Some(at) = words.len().checked_sub(n + 1) else { return Ok(None) };
    let Some(values) = words[at + 1..].iter().map(number).collect::<Option<Vec<_>>>() else { return Ok(None) };
    if dated && words[..at].iter().any(|w| !whole(w) && w.bytes().all(|c| c.is_ascii_digit() || b"+-".contains(&c)) && w.contains(char::is_numeric)) {
        return Err(format!("the parts of a date are not separated: {line}"));
    }
    if words[at].len() != 5 || !digits(words[at]) || !words[..at].iter().all(whole) || (at > 0) != dated || at > 3 { return Ok(None); }
    let mjd = words[at].parse().map_err(|_| "wrong day")?;
    let mut date = [0; 3];
    if dated && at != 3 { return Err(format!("the parts of a date are not separated: {line}")); }
    for (d, w) in date.iter_mut().zip(&words[..at]) { *d = w.parse().map_err(|_| format!("wrong date: {line}"))?; }
    Ok(Some(Row { date, mjd, values }))
}

fn table(line: &str) -> Option<usize> {
    let title = line.starts_with(BLANK).then(|| line.trim_matches(BLANK))?;
    TABLES.iter().position(|t| t.0 == title)
}

fn is_bulletin_a(line: &str) -> bool {
    let title = line.trim_matches(BLANK).strip_prefix('*').and_then(|t| t.strip_suffix('*'));
    line.starts_with(BLANK) && title.is_some_and(|t| t.trim_matches(' ') == "I E R S   B U L L E T I N - A")
}

/// The number of a month from its name or the first three letters of it.
fn month(name: &str) -> Outcome<i32> {
    let name = name.to_ascii_uppercase();
    MONTHS.iter().position(|m| *m == name || m[..3] == name).map(|m| m as i32 + 1).ok_or_else(|| format!("unknown month {name}"))
}

/// Finds the date of publication of a Bulletin A, and checks that volume and number belong to it.
fn publication(lines: &mut Lines) -> Outcome<i32> {
    let number = |w: &str| w.parse::<i32>().ok();
    for line in lines {
        let line = line.replace("Vol.", " Vol. ").replace("No.", " No. ");
        let words: Vec<&str> = line.split(BLANK).filter(|w| !w.is_empty()).collect();
        let [day, name, year, "Vol.", volume, "No.", week] = words[..] else { continue };
        let (Some(day), Some(year), Some(week)) = (number(day), number(year), number(week)) else { continue };
        let date = Date::new(year, month(name)?, day).ok_or_else(|| format!("wrong date: {line}"))?;
        if roman(year - 1987) != volume.to_ascii_uppercase() { return Err(format!("the volume does not belong to the year: {line}")); }
        // the week belongs to the year of its Thursday
        let monday = date.mjd() - (date.mjd() + 2).rem_euclid(7);
        let first = |mjd: i32| Date::new(Date::from_mjd(mjd).year, 1, 1).map_or(0, Date::mjd);
        let (of_thursday, new_year) = ((monday + 3 - first(monday + 3)) / 7 + 1, first(date.mjd()));
        let shifted = (new_year + 2).rem_euclid(7) == 3 && week == of_thursday - 1 || of_thursday == 1 && week == 53;
        return if week == of_thursday || shifted { Ok(date.mjd()) } else { Err(format!("the number does not belong to the week: {line}")) };
    }
    Err("the date of publication is missing".into())
}

fn roman(mut n: i32) -> String {
    let mut out = String::new();
    for (value, letters) in [(100, "C"), (90, "XC"), (50, "L"), (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")] {
        while n >= value { out += letters; n -= value; }
    }
    out
}

/// Skips lines up to the first that `find` accepts.
fn seek<T>(lines: &mut Lines, find: impl FnMut(&str) -> Option<T>) -> Outcome<T> { lines.find_map(find).ok_or_else(|| "unexpected end of the file".into()) }

/// What follows the number of a section and " - ", if it begins with three words in capitals.
fn section(line: &str, number: char) -> Option<&str> {
    let title = line.starts_with(' ').then(|| line.trim_start_matches(' ').strip_prefix(number)?.strip_prefix(" - "))??;
    let (first, rest) = title.split_once(' ')?;
    let (second, third) = rest.split_once(' ')?;
    let capitals = |w: &str| !w.is_empty() && w.bytes().all(|c| c.is_ascii_uppercase());
    (capitals(first) && capitals(second) && third.starts_with(|c: char| c.is_ascii_uppercase())).then_some(title)
}

fn title<'a>(line: &'a str) -> &'a str { if line.starts_with(BLANK) { line.trim_start_matches(BLANK) } else { "" } }

fn starts_final_values(line: &str) -> bool { ["Final values", "Final Bulletin B values"].iter().any(|t| title(line).starts_with(t)) }

fn ends_final_values(line: &str) -> bool { title(line).starts_with("Preliminary extension") }

impl File<'_, '_> {
    fn bulletin_b(&mut self, text: &str) -> Outcome {
        let mut lines = text.lines();
        let published = seek(&mut lines, |line| {
            let [day, name, year] = line.trim_start_matches(BLANK).trim_end_matches(' ').split(' ').collect::<Vec<_>>()[..] else { return None };
            let alphabetic = (3..10).contains(&name.len()) && name.bytes().all(|c| c.is_ascii_alphabetic());
            if !alphabetic || day.len() > 2 || year.len() != 4 { return None; }
            let (day, year) = (day.parse().ok()?, year.parse().ok()?);
            Some(month(&name[..3]).and_then(|m| Date::new(year, m, day).ok_or("wrong date of publication".into())))
        })??.mjd();
        let old = seek(&mut lines, |line| section(line, '1').map(|title| title.starts_with("EARTH ")))?;
        if old { self.smoothed(&mut lines, published) } else { self.final_values(&mut lines, published) }
    }

    /// The layout with names of months: the first section only tells which days of the second one are final.
    fn smoothed(&mut self, lines: &mut Lines, published: i32) -> Outcome {
        let line = |line: &str, n| -> Outcome<Option<Row>> {
            let Some(rest) = title(line).get(3..).filter(|_| MONTHS.iter().any(|m| title(line).starts_with(&m[..3]))) else { return Ok(None) };
            // the day of the month comes first
            let rest = rest.trim_start_matches(BLANK);
            let day = rest.find(BLANK).filter(|&i| rest[..i].parse::<i32>().is_ok());
            day.map_or(Ok(None), |i| row(&rest[i..], false, n))
        };
        seek(lines, |l| starts_final_values(l).then_some(()))?;
        let mut days: Option<(i32, i32)> = None;
        loop {
            let l = lines.next().ok_or("unexpected end of the file")?;
            if let Some(Row { mjd, .. }) = line(l, 6)? { days = Some(days.map_or((mjd, mjd), |(a, b)| (a.min(mjd), b.max(mjd)))); }
            else if ends_final_values(l) { break; }
        }
        let (first, last) = days.ok_or("there are no final values")?;
        let offsets = seek(lines, |l| {
            let title = section(l, '2').filter(|t| t.starts_with("SMOOTHED "))?;
            let (nutation, offsets) = (title.rfind("DPSI, DEPSILON"), title.rfind("dX, dY"));
            nutation.max(offsets).map(|_| offsets > nutation)
        })?;
        let mut itrf = self.versions.of_file(self.name);
        for l in lines {
            let Some(Row { mjd, values: v, .. }) = line(l, 7)?.filter(|r| r.mjd >= first) else { continue };
            let entry = EopEntry { x: v[0] * ARC_SECOND, y: v[1] * ARC_SECOND, ut1_utc: v[2], lod: MILLI * v[4], ..self.day(mjd, itrf(mjd)) };
            self.add(published, entry, if offsets { Group::Offsets } else { Group::Nutation }, [v[5], v[6]].map(|v| MILLI * ARC_SECOND * v));
            if mjd >= last { return Ok(()); }
        }
        Err("final values are missing".into())
    }

    /// The layout since 2010: the length of day comes in a table of its own.
    fn final_values(&mut self, lines: &mut Lines, published: i32) -> Outcome {
        let trimmed = |l: &str| l.trim_start_matches(BLANK).to_string();
        seek(lines, |l| starts_final_values(l).then_some(()))?;
        let mut days = BTreeMap::new();
        for l in lines.by_ref() {
            if let Some(Row { date, mjd, values }) = row(&trimmed(l), true, 10)? {
                if Date::new(date[0], date[1], date[2]) != Some(Date::from_mjd(mjd)) { return Err(format!("day {mjd} has the date {date:?}")); }
                days.insert(mjd, (values, f64::NAN));
            } else if ends_final_values(l) { break; }
        }
        let (&first, &last) = days.keys().next().zip(days.keys().last()).ok_or("there are no final values")?;
        seek(lines, |l| section(l, '3').map(|_| ()))?;
        for l in lines {
            let Some(Row { mjd, values, .. }) = row(&trimmed(l), true, 4)?.filter(|r| r.mjd >= first) else { continue };
            days.get_mut(&mjd).ok_or_else(|| format!("day {mjd} has a length but no other values"))?.1 = MILLI * values[0];
            if mjd >= last { break; }
        }
        let mut itrf = self.versions.of_file(self.name);
        for (mjd, (v, lod)) in days {
            if lod.is_nan() { return Err(format!("day {mjd} has no length")); }
            let mas = |v: f64| MILLI * ARC_SECOND * v;
            let entry = EopEntry { x: mas(v[0]), y: mas(v[1]), ut1_utc: MILLI * v[2], lod, ..self.day(mjd, itrf(mjd)) };
            self.add(published, entry, Group::Offsets, [mas(v[3]), mas(v[4])]);
        }
        Ok(())
    }
}

/// Units of the XML and CSV files, in the order of `NAMES`.
const NAMES: [&str; 9] = ["LOD", "X", "Y", "x_rate", "y_rate", "dPsi", "dEpsilon", "dX", "dY"];
const UNITS: [f64; 9] = [MILLI, ARC_SECOND, ARC_SECOND, ARC_SECOND * (1.0 / JULIAN_DAY), ARC_SECOND * (1.0 / JULIAN_DAY), MILLI * ARC_SECOND, MILLI * ARC_SECOND, MILLI * ARC_SECOND, MILLI * ARC_SECOND];

const WORDS: [&str; 4] = ["sec", "msec", "arcsec", "marcsec"];

/// The unit that a value of an XML file must have. Orekit does not look at the units that files name.
fn unit(name: &str) -> Option<&'static str> {
    match name { "UT1-UTC" => Some("sec"), "LOD" => Some("msec"), "X" | "Y" | "x_rate" | "y_rate" => Some("arcsec"), "dPsi" | "dEpsilon" | "dX" | "dY" => Some("marcsec"), _ => None }
}

/// What was read of a day in an XML file.
struct Day { date: Option<Date>, mjd: Option<i32>, ut1_utc: f64, values: [f64; 9] }

impl Day { const NEW: Self = Self { date: None, mjd: None, ut1_utc: f64::NAN, values: [f64::NAN; 9] }; }

#[derive(Clone, Copy, PartialEq)]
enum Content { Unknown, Daily, Final }

impl File<'_, '_> {
    fn xml(&mut self, text: &str) -> Outcome {
        let mut reader = Reader::new(text)?;
        // values of Bulletin A do not replace those that are there already
        let (mut content, mut rapid, mut day, mut buffer) = (Content::Unknown, false, Day::NEW, String::new());
        let mut itrf = self.versions.of_file(self.name);
        while let Some(event) = reader.next()? {
            match event {
                Event::Text(t) => buffer += &t,
                Event::Start { name, attributes } => {
                    buffer.clear();
                    let attribute = |key| attributes.iter().find(|a| a.0 == key).map(|a| a.1.as_str());
                    if content == Content::Unknown {
                        content = match name {
                            "timeSeries" => Content::Daily,
                            "Finals" => Content::Final,
                            "data" if attribute("product").is_some_and(|p| ["BulletinA", "BulletinB"].iter().any(|b| p.starts_with(b)) || p.starts_with("EOP") && p.ends_with("C04")) => Content::Daily,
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
                Event::End(name) => match (content, name) {
                    _ if WORDS.contains(&buffer.as_str()) && unit(name).is_some_and(|u| u != buffer) => return Err(format!("{name} in {buffer}, which Orekit misreads")),
                    (Content::Unknown, _) => {}
                    (Content::Daily, "dataEOP") | (Content::Final, "EOPSet") => self.end_day(&day, content == Content::Final, &mut itrf)?,
                    (Content::Daily, "pole" | "UT" | "nutation") | (Content::Final, "bulletinA") => rapid = false,
                    _ if buffer.is_empty() => {}
                    _ => day.set(name, &buffer, content == Content::Final, rapid).ok_or_else(|| format!("line {}: wrong value of {name}", reader.line()))?,
                },
            }
        }
        Ok(())
    }

    fn end_day(&mut self, day: &Day, with_rates: bool, itrf: &mut impl FnMut(i32) -> ItrfVersion) -> Outcome {
        let mjd = day.date.zip(day.mjd).filter(|(d, mjd)| d.mjd() == *mjd).ok_or("a day without or with inconsistent dates")?.1;
        let [lod, x, y, x_rate, y_rate, dd_psi, dd_epsilon, dx, dy] = day.values;
        if day.ut1_utc.is_nan() || x.is_nan() || y.is_nan() { return Ok(()); }
        // Orekit does not use the rates of daily files
        let [x_rate, y_rate] = if with_rates { [x_rate, y_rate] } else { [f64::NAN; 2] };
        let entry = EopEntry { ut1_utc: day.ut1_utc, lod, x, y, x_rate, y_rate, ..self.day(mjd, itrf(mjd)) };
        if dd_psi.is_nan() { self.add(mjd, entry, Group::Offsets, [dx, dy]); } else { self.add(mjd, entry, Group::Nutation, [dd_psi, dd_epsilon]); }
        Ok(())
    }
}

impl Day {
    /// Takes the text of an element, or returns nothing if it is wrong.
    fn set(&mut self, name: &str, text: &str, finals: bool, rapid: bool) -> Option<()> {
        let whole = || text.parse::<i32>().ok();
        match name {
            "dateYear" if !finals => self.date = Some(Date::new(whole()?, 1, 1)?),
            "dateMonth" if !finals => self.date = Some(Date::new(self.date?.year, whole()?, 1)?),
            "dateDay" if !finals => self.date = Some(Date::new(self.date?.year, self.date?.month, whole()?)?),
            "date" if finals => {
                let parts: Vec<i32> = text.split('-').map(|p| p.parse().ok()).collect::<Option<_>>()?;
                let [year, month, day] = parts[..] else { return None };
                self.date = Some(Date::new(year, month, day)?);
            }
            "MJD" => self.mjd = Some(whole()?),
            _ => {
                let (place, unit) = match NAMES.iter().position(|n| *n == name) {
                    Some(k) => (&mut self.values[k], UNITS[k]),
                    None if name == if finals { "UT1_UTC" } else { "UT1-UTC" } => (&mut self.ut1_utc, 1.0),
                    None => return Some(()),
                };
                if !rapid || place.is_nan() { *place = text.trim_ascii().parse::<f64>().ok()? * unit; }
            }
        }
        Some(())
    }
}

impl File<'_, '_> {
    /// Orekit takes all values in seconds and arcseconds, although Bulletins A and B have thousandths of them. Here such files are errors.
    fn csv(&mut self, text: &str) -> Outcome {
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap_or("").split(';').collect();
        let column = |name: &str| header.iter().rposition(|h| *h == name);
        let need = |name: &str| column(name).ok_or_else(|| format!("there is no column {name}"));
        let days = [need("MJD")?, need("Year")?, need("Month")?, need("Day")?];
        let values = [need("x_pole")?, need("y_pole")?, need("UT1-UTC")?, need("LOD")?].map(Some);
        let group = if column("dX").and(column("dY")).is_some() { Group::Offsets } else { Group::Nutation };
        let (a, b) = if column("dX").is_some() { ("dX", "dY") } else { ("dPsi", "dEpsilon") };
        let offsets = [need(a)?, need(b)?].map(Some);
        let mut itrf = self.versions.of_file(self.name);
        let start = self.parts.len();
        for (n, line) in lines.enumerate() {
            let fields: Vec<&str> = line.split(';').collect();
            let field = |i: usize| fields.get(i).copied().unwrap_or("");
            let wrong = || format!("line {}: cannot read {line}", n + 2);
            let mut date = [0; 4];
            for (d, i) in date.iter_mut().zip(days) { *d = field(i).parse().map_err(|_| wrong())?; }
            let mjd = date[0];
            if Date::new(date[1], date[2], date[3]).map(Date::mjd) != Some(mjd) { return Err(wrong()); }
            let number = |i: Option<usize>, unit: f64| match i.map_or("", field) { "" => Ok(f64::NAN), t => t.trim_ascii().parse::<f64>().map(|v| v * unit).map_err(|_| wrong()) };
            let entry = EopEntry {
                x: number(values[0], ARC_SECOND)?, y: number(values[1], ARC_SECOND)?, ut1_utc: number(values[2], 1.0)?, lod: number(values[3], 1.0)?,
                x_rate: number(column("x_rate"), ARC_SECOND * (1.0 / JULIAN_DAY))?, y_rate: number(column("y_rate"), ARC_SECOND * (1.0 / JULIAN_DAY))?, ..self.day(mjd, itrf(mjd))
            };
            let offsets = [number(offsets[0], ARC_SECOND)?, number(offsets[1], ARC_SECOND)?];
            if entry.ut1_utc.abs() > 1.0 || group == Group::Offsets && offsets.iter().any(|o| o.abs() > 0.01 * ARC_SECOND) { return Err(format!("line {}: values in thousandths of a second", n + 2)); }
            self.add(mjd, entry, group, offsets);
        }
        if self.parts.len() == start { Err("there are no days".into()) } else { Ok(()) }
    }
}
