//! Gravity field files in the SHM format of GFZ, the GRGS format, and those of the EGM and SHA models.
use super::{blank, complete, first_missing, has_room, incomplete, index, no_term, number, other_date, put, wanted, word, words, GravityFile, Part, Spans, TideSystem, Varying};
use crate::errors::{Error, Orekit};
use crate::gnss::Lines;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_YEAR};
use std::collections::HashMap;

type Outcome<T = ()> = Result<T, Error>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GravityFormat {
    Icgem,
    Shm,
    Grgs,
    /// Such a file does not say which radius and mu it is for: here those of the EGM96 model.
    Egm,
    /// The same with the constants of WGS 84.
    EgmWgs84,
    Sha,
}

/// Coefficients (C, S) by `index` with NaN where there is none, and drifts per year since a date. They are normalized unless `plain`.
struct Table { degree: usize, order: usize, plain: bool, values: Vec<[f64; 2]>, drifts: Vec<[f64; 2]>, reference: Option<Epoch>, tides: TideSystem,
    /// Those of a file that is too short for all coefficients of its degree, by degree, order and whether it is a drift: a table for all of them could take all memory.
    few: Option<HashMap<(usize, usize, bool), [f64; 2]>> }

impl Table {
    /// For a file with so many bytes, which needs no more room than it has coefficients, unless they may be missing.
    fn new(degree: usize, order: usize, bytes: usize, missing: bool) -> Self {
        let few = (!has_room(degree, order, bytes, missing)).then(HashMap::new);
        let values = if few.is_some() { Vec::new() } else { vec![[f64::NAN; 2]; index(degree + 1, 0)] };
        Self { degree, order, plain: false, values, drifts: Vec::new(), reference: None, tides: TideSystem::Unknown, few }
    }

    fn wanted(&self, n: i32, m: i32) -> Option<(usize, usize)> { wanted(n, m, self.degree, self.order) }

    /// Adds a coefficient or its drift, which must be wanted. C and S are read one after the other.
    fn add(&mut self, at: (usize, usize), cs: [&str; 2], drift: bool, how: &mut Reading) -> Option<()> {
        if drift && self.few.is_none() && self.drifts.is_empty() { self.drifts = vec![[f64::NAN; 2]; self.values.len()]; }
        let place = match &mut self.few { Some(few) => few.entry((at.0, at.1, drift)).or_insert([f64::NAN; 2]), None => &mut (if drift { &mut self.drifts } else { &mut self.values })[index(at.0, at.1)] };
        for (place, text) in place.iter_mut().zip(cs) { put(place, number(text)?, at, how)?; }
        Some(())
    }

    fn finish(self, mu: f64, radius: f64, missing: bool) -> Outcome<GravityFile> {
        let Self { degree, order, plain, mut values, drifts, reference, tides, few } = self;
        if let Some(few) = few { return Err(first_missing(degree, order, |n, m| !few.contains_key(&(n, m, false))).filter(|_| !missing).unwrap_or_else(|| Error::refused(format!("a file with {degree} for its degree")))); }
        complete(&mut values, degree, order, missing)?;
        let mut varying = Varying::default();
        if !drifts.is_empty() {
            let reference = reference.ok_or_else(|| Error::refused("drifts without a date of reference"))?;
            varying = Varying { spans: Some(Spans::new(Some(0))), containers: vec![vec![None; values.len()]], parts: Vec::new() };
            for (i, drift) in drifts.iter().copied().enumerate().filter(|(_, d)| !d[0].is_nan()) {
                varying.containers[0][i] = Some(varying.parts.len());
                varying.parts.push(Part { trend: drift.map(|d| d * (1.0 / JULIAN_YEAR)), ..Part::new(std::mem::replace(&mut values[i], [0.0; 2]), reference) });
            }
        }
        Ok(GravityFile { mu, radius, degree, order, constant: values, varying, drifts, normalized: !plain, tides })
    }
}

fn noon(year: i32, month: i32, day: i32) -> Outcome<Epoch> { Ok(Scale::Tt.to_epoch(&DateTime { date: Date::new(year, month, day)?, hour: 12, minute: 0, second: TimeOffset::ZERO })) }

impl GravityFile {
    /// Reads coefficients up to `degree` and `order`, or as many as the file has.
    pub fn parse_as(format: GravityFormat, text: &[u8], degree: usize, order: usize) -> Outcome<Self> {
        Self::read(format, text, degree, order, false, &mut Reading::strict())
    }

    /// The same, strictly or like Orekit, see [`crate::reading`]. If they may be `missing`, coefficients that the file does not have are zero.
    pub fn read(format: GravityFormat, text: &[u8], degree: usize, order: usize, missing: bool, how: &mut Reading) -> Outcome<Self> {
        let file = Self::read_raw(format, text, degree, order, missing, how)?;
        if file.normalized { Ok(file) } else { file.scaled(|x, f| x / f) }
    }

    /// The same without normalization, whether the file has it or not.
    pub fn read_plain(format: GravityFormat, text: &[u8], degree: usize, order: usize, missing: bool, how: &mut Reading) -> Outcome<Self> {
        let file = Self::read_raw(format, text, degree, order, missing, how)?;
        if file.normalized { file.plain() } else { Ok(file) }
    }

    pub(crate) fn read_raw(format: GravityFormat, text: &[u8], degree: usize, order: usize, missing: bool, how: &mut Reading) -> Outcome<Self> {
        // headers may hold names in any encoding
        let text = String::from_utf8_lossy(text);
        let lines = Lines(&text).enumerate().map(|(i, line)| (i + 1, line));
        let wanted = Wanted { degree, order, bytes: text.len(), missing };
        match format {
            GravityFormat::Icgem => Self::icgem(&text, degree, order, missing, how),
            GravityFormat::Shm => shm(lines, wanted, how),
            GravityFormat::Grgs => grgs(lines, wanted, how),
            GravityFormat::Egm => egm(lines, wanted, how)?.finish(3.986004415e14, 6378136.3, missing),
            GravityFormat::EgmWgs84 => egm(lines, wanted, how)?.finish(3.986004418e14, 6378137.0, missing),
            GravityFormat::Sha => sha(lines, wanted, how),
        }
    }
}

/// Which coefficients are wanted, the length of the file, and whether some may be missing.
#[derive(Clone, Copy)]
struct Wanted { degree: usize, order: usize, bytes: usize, missing: bool }

impl Wanted {
    /// A table for a file that says it has this degree.
    fn table(self, found: i32, how: &mut Reading) -> Option<Table> {
        if found < 0 { return how.fail(no_term(found, 0, found, found)); }
        let degree = self.degree.min(found as usize);
        Some(Table::new(degree, self.order.min(degree), self.bytes, self.missing))
    }
}

/// Number of characters as Java counts them.
fn length(line: &str) -> usize { if line.is_ascii() { line.len() } else { line.encode_utf16().count() } }

/// A part of a line from one of Java's characters to another.
fn part(line: &str, from: usize, to: usize) -> Option<String> { let all: Vec<u16> = line.encode_utf16().take(to).collect(); all.get(from..to).map(String::from_utf16_lossy) }

/// A whole number that is part of a date. Java ends with a text that is too short for it.
fn digits(text: &str, from: usize, to: usize, how: &mut Reading) -> Option<i32> {
    if text.len() < to { return how.break_off(Error::unchecked(format!("the date {text}, which is too short"))); }
    text.get(from..to)?.parse().ok()
}

fn shm<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<GravityFile> {
    const READER: &str = "SHMFormatReader";
    let first = lines.next().ok_or_else(|| incomplete(READER))?.1;
    let short = |how: &mut Reading| how.stop(Error::unchecked("the first line is too short"));
    if length(first) < 6 { return Err(short(how)); }
    if !first.starts_with("FIRST ") { return Err(incomplete(READER)); }
    if length(first) < 56 { return Err(short(how)); }
    if part(first, 49, 56).is_none_or(|p| p != "SHM    ") { return Err(incomplete(READER)); }
    let (mut constants, mut table, mut found) = (None, None, false);
    // the drifts, by the highest degree and order of one in any table
    let mut drifts: Option<(usize, usize)> = None;
    for (n, line) in lines.filter(|l| length(l.1) >= 6) {
        let tab: Vec<&str> = if line.starts_with(blank) { continue } else { words(line) };
        // Orekit compares only so many letters of this one
        let name = if line.starts_with("GRCOEF") { "GRCOEF" } else { tab[0] };
        if name == "SHM" && table.is_some() { how.lost(n, "a second table, which replaces the first one")?; }
        let mut read = |how: &mut Reading| -> Option<()> {
            match name {
                "EARTH" => constants = Some((number(word(&tab, 1, how)?)?, number(word(&tab, 2, how)?)?)),
                "SHM" => {
                    let reference = table.as_ref().and_then(|t: &Table| t.reference);
                    let line = line.to_lowercase();
                    let tides = if line.contains("exclusive permanent tide") { TideSystem::TideFree } else { TideSystem::Unknown };
                    table = Some(Table { plain: !line.contains("fully normalized"), tides, reference, ..wanted.table(word(&tab, 1, how)?.parse().ok()?, how)? });
                }
                "GRCOF2" | "GRCOEF" | "GRDOTA" => {
                    let at = (word(&tab, 1, how)?.parse().ok()?, word(&tab, 2, how)?.parse().ok()?);
                    let Some(table) = &mut table else { return how.break_off(Error::unchecked("a coefficient before the degree of the file")) };
                    let drift = name == "GRDOTA";
                    found = true;
                    let Some((n, m)) = table.wanted(at.0, at.1) else { return Some(()) };
                    // without S, C is read nevertheless
                    table.add((n, m), [word(&tab, 3, how)?, tab.get(4).copied().unwrap_or("0")], drift, how)?;
                    word(&tab, 4, how)?;
                    if drift {
                        drifts = Some(drifts.map_or((n, m), |d| (d.0.max(n), d.1.max(m))));
                        let day = word(&tab, 7, how)?;
                        let day = [digits(day, 0, 4, how)?, digits(day, 4, 6, how)?, digits(day, 6, 8, how)?];
                        let date = match noon(day[0], day[1], day[2]) { Ok(date) => date, Err(e) => return how.break_off(e) };
                        let known = *table.reference.get_or_insert(date);
                        if known != date { return how.fail(other_date(known, date)); }
                    }
                }
                _ => {}
            }
            Some(())
        };
        read(how).ok_or_else(|| how.error(n, line))?;
    }
    let (mu, radius) = constants.ok_or_else(|| incomplete(READER))?;
    let mut table = table.filter(|_| found).ok_or_else(|| incomplete(READER))?;
    if let (Some((degree, order)), None) = (drifts, &table.few) {
        let all = || (0..=degree).flat_map(|n| (0..=n.min(order)).map(move |m| (n, m)));
        // drifts of coefficients that the last table does not have
        if let Some((n, m)) = all().find(|&(n, m)| n > table.degree || m > table.order) { return Err(no_term(n as i32, m as i32, table.degree as i32, table.order as i32)); }
        // those of a table before are zero in the last one
        if table.drifts.is_empty() { table.drifts = vec![[f64::NAN; 2]; table.values.len()]; }
        for (n, m) in all() { let d = &mut table.drifts[index(n, m)]; if d[0].is_nan() { *d = [0.0; 2]; } }
    }
    table.finish(mu, radius, wanted.missing)
}

/// A number with at most one digit before its point and two in its exponent, and the text after it, which may be another number.
fn real(text: &str) -> Option<(f64, &str)> { let (own, rest) = written_real(text)?; Some((number(own)?, rest)) }

fn written_real(text: &str) -> Option<(&str, &str)> {
    let text = text.trim_start_matches(blank);
    let end = text.find(['e', 'E', 'd', 'D'])? + 4;
    let (own, rest) = (text.get(..end)?, &text[end..]);
    let digits = |t: &str| t.bytes().all(|c| c.is_ascii_digit());
    let (before, after) = own[..end - 4].split_once('.')?;
    let before = before.strip_prefix(['+', '-']).unwrap_or(before);
    let well_formed = before.len() < 2 && digits(before) && !after.is_empty() && digits(after) && own[end - 3..].starts_with(['+', '-']) && digits(&own[end - 2..]);
    well_formed.then_some((own, rest))
}

fn is_count(text: &str) -> bool { !text.is_empty() && text.bytes().all(|c| c.is_ascii_digit()) }

/// A number without a sign. Java ends with one that is too large, or is not there.
fn count(text: &str, how: &mut Reading) -> Option<i32> { text.parse().ok().or_else(|| how.break_off(Error::unchecked(format!("{text} for a whole number")))) }

fn grgs<'a>(lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<GravityFile> {
    let (mut constants, mut reference, mut table, mut found) = ((f64::NAN, f64::NAN), None, None, false);
    for (n, line) in lines {
        let words = || words(line);
        let mut read = |how: &mut Reading| -> Option<()> {
            // only one more column than these nine words
            if n == 6 && words().len() > 10 { return None; }
            match n {
                1 => line.trim_start_matches(blank).starts_with("FIELD - ").then_some(())?,
                2 => (line.starts_with(blank) && words() == ["AE", "1/F", "GM", "OMEGA"]).then_some(())?,
                3 => {
                    let (radius, rest) = real(line)?;
                    let (mu, rest) = real(real(rest)?.1)?;
                    if !real(rest)?.1.trim_matches(blank).is_empty() { return None; }
                    constants = (mu, radius);
                }
                4 => {
                    let ["REFERENCE", "DATE", ":", year] = words()[..] else { return None };
                    let (year, zeros) = year.split_once('.')?;
                    if zeros.is_empty() || zeros.bytes().any(|c| c != b'0') || !is_count(year) { return None; }
                    reference = noon(count(year, how)?, 1, 1).ok();
                }
                5 => {
                    let words = words();
                    let ["MAXIMAL", "DEGREE", ":", found, ..] = words[..] else { return None };
                    // something must follow, if only a blank
                    if words.len() == 4 && !line.ends_with(blank) || !is_count(found) { return None; }
                    table = Some(Table { reference, ..wanted.table(count(found, how)?, how)? });
                }
                6 => (words().join(" ").trim_end_matches(" LIB") == "L M DOT CBAR SBAR SIGMA C SIGMA S" && ["SIGMA C", "SIGMA S"].iter().all(|s| line.contains(s))).then_some(())?,
                _ => {
                    let (degree, order, dot) = (line.get(0..3)?, line.get(3..6)?, line.get(6..9)?);
                    if dot != "DOT" && dot != "   " || ![degree, order].iter().all(|t| t.bytes().all(|c| c == b' ' || c.is_ascii_digit())) { return None; }
                    let (c, rest) = written_real(&line[9..])?;
                    let (s, rest) = written_real(rest)?;
                    // two uncertainties, and maybe a number
                    let rest = written_real(written_real(rest)?.1)?.1;
                    if !rest.is_empty() && !rest.starts_with(blank) || !rest.trim_matches(blank).bytes().all(|c| c.is_ascii_digit()) { return None; }
                    found = true;
                    let (degree, order) = (count(degree.trim_matches(' '), how)?, count(order.trim_matches(' '), how)?);
                    let table = table.as_mut()?;
                    let Some(at) = table.wanted(degree, order) else { return Some(()) };
                    table.add(at, [c, s], dot == "DOT", how)?;
                }
            }
            Some(())
        };
        read(how).ok_or_else(|| how.error(n, line))?;
    }
    table.filter(|_| found).ok_or_else(|| incomplete("GRGSFormatReader"))?.finish(constants.0, constants.1, wanted.missing)
}

fn egm<'a>(lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<Table> {
    const READER: &str = "EGMFormatReader";
    // the table grows with the degrees that come, as far as the file could fill it
    let mut table = Table::new(0, 0, wanted.bytes, wanted.missing);
    let mut few = HashMap::new();
    let mut largest: Option<(usize, usize)> = None;
    for (line_number, line) in lines.filter(|l| length(l.1) >= 15) {
        let tab = words(line);
        let mut read = |how: &mut Reading| {
            let [n, m] = [word(&tab, 0, how)?.parse::<i32>().ok()?, word(&tab, 1, how)?.parse::<i32>().ok()?];
            let (n, m) = (usize::try_from(n).ok()?, usize::try_from(m).ok()?);
            if n > wanted.degree || m > wanted.order { return Some(()); }
            if m > n { return how.fail(Error::unchecked(format!("coefficient {n}, {m}, for which Orekit makes room until there is no memory left"))); }
            let place = if has_room(n, n, wanted.bytes, wanted.missing) {
                if n > table.degree { (table.degree, table.order) = (n, n); table.values.resize(index(n + 1, 0), [f64::NAN; 2]); }
                &mut table.values[index(n, m)]
            } else { few.entry((n, m, false)).or_insert([f64::NAN; 2]) };
            put(&mut place[0], number(word(&tab, 2, how)?)?, (n, m), how)?;
            put(&mut place[1], number(word(&tab, 3, how)?)?, (n, m), how)?;
            largest = Some(largest.map_or((n, m), |l| (l.0.max(n), l.1.max(m))));
            Some(())
        };
        read(how).ok_or_else(|| how.error(line_number, line))?;
        // Orekit reads such a line, and no more after it
        if tab.len() != 6 { return Err(how.wrong(incomplete(READER))); }
    }
    let (degree, order) = largest.ok_or_else(|| incomplete(READER))?;
    if !few.is_empty() {
        for (i, cs) in table.values.iter().enumerate().filter(|(_, cs)| !cs[0].is_nan()) { let (n, m) = super::place(i); few.insert((n, m, false), *cs); }
        return Ok(Table { degree, order, few: Some(few), ..table });
    }
    table.values.truncate(index(degree + 1, 0));
    Ok(Table { degree, order, ..table })
}

/// Such files are read as a whole: also a coefficient that is not wanted must be there.
fn sha<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<GravityFile> {
    let Some((n, header)) = lines.next() else {
        // Orekit has room for this degree before it reads anything
        if !wanted.missing { return Table::new(120, 120, wanted.bytes, false).finish(f64::NAN, f64::NAN, false); }
        how.lost(0, "the file is empty")?;
        return Table::new(wanted.degree.min(120), wanted.order.min(wanted.degree).min(120), wanted.bytes, true).finish(f64::NAN, f64::NAN, true);
    };
    let is_real = |t: &str| written_real(t).is_some_and(|(_, rest)| rest.is_empty());
    // Java reads these numbers as they are
    let value = |t: &str| t.parse::<f64>().ok();
    let read = |how: &mut Reading| {
        let [mu, radius, degree, order] = words(header)[..] else { return None };
        if !is_real(mu) || !is_real(radius) || !is_count(degree) || !is_count(order) { return None; }
        let (mu, radius) = (value(mu)?, value(radius)?);
        let (found, orders) = (degree.parse::<i32>().ok()?, order.parse::<i32>().ok()?);
        // Orekit reads an order one above the degree, and fails with larger ones
        if orders > found.saturating_add(1) { return how.break_off(Error::unchecked(format!("an order of {orders} for degree {found}"))); }
        // it has values for these three in any case
        if found == 0 { return how.fail(no_term(1, 0, found, orders)); }
        if orders == 0 { return how.fail(no_term(1, 1, found, orders)); }
        Some((mu, radius, found as usize, orders as usize))
    };
    let (mu, radius, found, orders) = read(how).ok_or_else(|| how.error(n, header))?;
    let mut table = Table::new(found, orders, wanted.bytes, wanted.missing);
    for (at, c) in [((0, 0), "1.0"), ((1, 0), "0.0"), ((1, 1), "0.0")] { table.add(at, [c, "0.0"], false, how); }
    for (n, line) in lines {
        let mut read = |how: &mut Reading| {
            let [n, m, c, s, error_c, error_s] = words(line)[..] else { return None };
            if !is_count(n) || !is_count(m) || ![c, s, error_c, error_s].iter().all(|t| is_real(t)) { return None; }
            let (n, m) = (n.parse::<i32>().ok()?, m.parse::<i32>().ok()?);
            let Some(at) = table.wanted(n, m) else { return how.fail(no_term(n, m, found as i32, orders as i32)) };
            table.add(at, [c, s], false, how)
        };
        read(how).ok_or_else(|| how.error(n, line))?;
    }
    let mut file = table.finish(mu, radius, wanted.missing)?;
    file.constant.truncate(index(found.min(wanted.degree) + 1, 0));
    Ok(GravityFile { degree: found.min(wanted.degree), order: orders.min(found).min(wanted.order).min(wanted.degree), ..file })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHM: &str = "FIRST                                            SHM     GFZ\nEARTH 0.3986004415D+15 0.6378136460D+07\nSHM 2 2 1.00 fully normalized\n\
        GRCOF2 2 0 -4.8D-04 0 0 0\nGRCOF2 2 1 0 0 0 0\nGRCOF2 2 2 2.4D-06 -1.4D-06 0 0\nGRDOTA 2 0 1D-11 0 0 0 19970101\n";
    const GRGS: &str = "FIELD - X\n AE 1/F GM OMEGA\n0.637D+070.298D+030.398D+150.729D-04\nREFERENCE DATE : 1997.00\nMAXIMAL DEGREE :   2     X\n L  M DOT CBAR SBAR SIGMA C SIGMA S\n\
        \x20 2  0   -.480E-030.000E+00  .1E-11  .0E+00\n  2  0DOT .100E-10 .000E+00  .1E-11  .0E+00\n  2  1    .000E+00 .000E+00  .1E-11  .0E+00\n  2  2    .240E-05-.140E-05  .1E-11  .0E+00\n";

    #[test]
    fn drifts_begin_at_the_reference_date() {
        for (format, text) in [(GravityFormat::Shm, SHM), (GravityFormat::Grgs, GRGS)] {
            let file = GravityFile::parse_as(format, text.as_bytes(), 9, 9).unwrap();
            let at = |years: f64| file.at(noon(1997, 1, 1).unwrap().shifted(years * JULIAN_YEAR)).unwrap()(2, 0)[0];
            assert!((at(0.0) + 4.8e-4).abs() < 1e-18 && (at(2.0) + 4.8e-4 - 2e-11).abs() < 1e-18, "{format:?}");
            assert_eq!((file.degree, file.order), (2, 2));
        }
    }

    #[test]
    fn missing_and_repeated_coefficients_are_errors() {
        let read = |format, text: &str| GravityFile::parse_as(format, text.as_bytes(), 9, 9).is_ok();
        let all = "2 0 -4.8D-04 0.0 0.0 0.0\n2 1 0.0 0.0 0.0 0.0\n2 2 2.4D-06 -1.4D-06 0.0 0.0\n";
        assert!(read(GravityFormat::Egm, all) && read(GravityFormat::Sha, " .49E+13 .17E+07 2 2\n2 0 -4.8E-04 0.0E+00 .0E+00 .0E+00\n2 1 .0E+00 .0E+00 .0E+00 .0E+00\n2 2 2.4E-06 -1.4E-06 .0E+00 .0E+00\n"));
        assert!(!read(GravityFormat::Egm, &format!("{all}{all}")) && !read(GravityFormat::Egm, &all.replace("2 1", "2 3")) && !read(GravityFormat::Egm, &all.replace("2 1 0.0", "2 0 0.0")));
        assert!(!read(GravityFormat::Shm, &SHM.replace("GRCOF2 2 2", "GRCOF2 2 1")) && !read(GravityFormat::Grgs, &GRGS.replace("1997.00", "1997.50")));
        assert!(read(GravityFormat::Grgs, &GRGS.replace(":   2     X", ": 2 ")) && !read(GravityFormat::Grgs, &GRGS.replace(":   2     X", ": 2")));
        assert!(read(GravityFormat::Grgs, &GRGS.replace("SBAR SIGMA", "SBAR \t SIGMA")) && !read(GravityFormat::Grgs, &GRGS.replace("SIGMA S", "SIGMA  S")));
        for n in 0..GRGS.len() { let _ = (read(GravityFormat::Grgs, &GRGS[..n]), read(GravityFormat::Shm, &SHM[..n.min(SHM.len())])); }
    }
}
