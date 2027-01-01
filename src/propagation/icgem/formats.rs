//! Gravity field files in the SHM format of GFZ, the GRGS format, and those of the EGM and SHA models.
use super::{blank, complete, fits, has_room, index, number, wanted, words, GravityFile, Part, Spans, TideSystem, Varying};
use crate::gnss::Lines;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_YEAR};

type Outcome<T = ()> = Result<T, String>;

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

/// Whether a coefficient has no value yet. A zero may be given again.
fn is_free(cs: [f64; 2]) -> bool { cs[0].is_nan() || cs == [0.0; 2] }

/// Coefficients (C, S) by `index` with NaN where there is none, and drifts per year since a date. They are normalized unless `plain`.
struct Table { degree: usize, order: usize, plain: bool, values: Vec<[f64; 2]>, drifts: Vec<[f64; 2]>, reference: Option<Epoch>, tides: TideSystem }

impl Table {
    fn new(degree: usize, order: usize) -> Self { Self { degree, order: order.min(degree), plain: false, values: vec![[f64::NAN; 2]; index(degree + 1, 0)], drifts: Vec::new(), reference: None, tides: TideSystem::Unknown } }

    fn wanted(&self, n: i32, m: i32) -> Option<(usize, usize)> { wanted(n, m, self.degree, self.order) }

    /// Adds a coefficient or its drift, which must be wanted.
    fn add(&mut self, n: usize, m: usize, cs: [f64; 2], drift: bool) -> Option<()> {
        if drift && self.drifts.is_empty() { self.drifts = vec![[f64::NAN; 2]; self.values.len()]; }
        let place = &mut (if drift { &mut self.drifts } else { &mut self.values })[index(n, m)];
        is_free(*place).then(|| *place = cs)
    }

    fn finish(self, mu: f64, radius: f64, missing: bool) -> Outcome<GravityFile> {
        let Self { degree, order, plain, mut values, drifts, reference, tides } = self;
        complete(&mut values, degree, order, missing)?;
        let mut varying = Varying::default();
        if !drifts.is_empty() {
            let reference = reference.ok_or("drifts need a date of reference")?;
            varying = Varying { spans: Some(Spans::new(Some(0))), containers: vec![vec![None; values.len()]], parts: Vec::new() };
            for (i, drift) in drifts.iter().copied().enumerate().filter(|(_, d)| !d[0].is_nan()) {
                varying.containers[0][i] = Some(varying.parts.len());
                varying.parts.push(Part { trend: drift.map(|d| d * (1.0 / JULIAN_YEAR)), ..Part::new(std::mem::replace(&mut values[i], [0.0; 2]), reference) });
            }
        }
        Ok(GravityFile { mu, radius, degree, order, constant: values, varying, drifts, normalized: !plain, tides })
    }
}

fn noon(year: i32, month: i32, day: i32) -> Option<Epoch> { Some(Scale::Tt.to_epoch(&DateTime { date: Date::new(year, month, day).ok()?, hour: 12, minute: 0, second: TimeOffset::ZERO })) }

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
            GravityFormat::Grgs => grgs(lines, wanted),
            GravityFormat::Egm => egm(lines, wanted)?.finish(3.986004415e14, 6378136.3, missing),
            GravityFormat::EgmWgs84 => egm(lines, wanted)?.finish(3.986004418e14, 6378137.0, missing),
            GravityFormat::Sha => sha(lines, wanted, how),
        }
    }
}

/// Which coefficients are wanted, the length of the file, and whether some may be missing.
#[derive(Clone, Copy)]
struct Wanted { degree: usize, order: usize, bytes: usize, missing: bool }

impl Wanted {
    /// A table for a file that says it has this degree.
    fn table(self, found: usize) -> Option<Table> {
        let degree = self.degree.min(found);
        fits(degree, self.order, self.bytes, self.missing).then(|| Table::new(degree, self.order))
    }

    /// The same, also for a small table that the file cannot fill.
    fn table_or_room(self, found: usize) -> Option<Table> {
        let degree = self.degree.min(found);
        has_room(degree, self.order, self.bytes, self.missing).then(|| Table::new(degree, self.order))
    }
}

/// Number of characters as Java counts them.
fn length(line: &str) -> usize { if line.is_ascii() { line.len() } else { line.encode_utf16().count() } }

/// A part of a line from one of Java's characters to another.
fn part(line: &str, from: usize, to: usize) -> Option<String> { let all: Vec<u16> = line.encode_utf16().take(to).collect(); all.get(from..to).map(String::from_utf16_lossy) }

fn cannot_read(n: usize, line: &str) -> String { format!("cannot read line {n}: {}", line.trim_end()) }

fn shm<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<GravityFile> {
    let first = lines.next().map_or("", |l| l.1);
    if !first.starts_with("FIRST ") || part(first, 49, 56).is_none_or(|p| p != "SHM    ") { return Err("not a gravity field file in SHM format".into()); }
    let (mut constants, mut table, mut found) = (None, None, false);
    // the drifts, by the highest degree and order of one in any table
    let mut drifts: Option<(usize, usize)> = None;
    for (n, line) in lines.filter(|l| length(l.1) >= 6) {
        let tab: Vec<&str> = if line.starts_with(blank) { continue } else { words(line) };
        // Orekit compares only so many letters of this one
        let name = if line.starts_with("GRCOEF") { "GRCOEF" } else { tab[0] };
        if name == "SHM" && table.is_some() { how.must(n, "a second table, which replaces the first one")?; }
        let mut impossible = false;
        let mut read = || -> Option<()> {
            match name {
                "EARTH" => constants = Some((number(tab.get(1)?)?, number(tab.get(2)?)?)),
                "SHM" => {
                    let reference = table.as_ref().and_then(|t: &Table| t.reference);
                    let line = line.to_lowercase();
                    let tides = if line.contains("exclusive permanent tide") { TideSystem::TideFree } else { TideSystem::Unknown };
                    table = Some(Table { plain: !line.contains("fully normalized"), tides, reference, ..wanted.table_or_room(tab.get(1)?.parse::<i32>().ok()?.try_into().ok()?)? });
                }
                "GRCOF2" | "GRCOEF" | "GRDOTA" => {
                    let (table, drift) = (table.as_mut()?, name == "GRDOTA");
                    found = true;
                    let Some((n, m)) = table.wanted(tab.get(1)?.parse().ok()?, tab.get(2)?.parse().ok()?) else { return Some(()) };
                    table.add(n, m, [number(tab.get(3)?)?, number(tab.get(4)?)?], drift)?;
                    if drift {
                        drifts = Some(drifts.map_or((n, m), |d| (d.0.max(n), d.1.max(m))));
                        let part = |a, b| tab.get(7)?.get(a..b)?.parse::<i32>().ok();
                        let day = [part(0, 4)?, part(4, 6)?, part(6, 8)?];
                        let date = noon(day[0], day[1], day[2]);
                        impossible = date.is_none();
                        let date = date?;
                        if *table.reference.get_or_insert(date) != date { return None; }
                    }
                }
                _ => {}
            }
            Some(())
        };
        if read().is_none() { return Err(if impossible { how.end(n, "an impossible date") } else { cannot_read(n, line) }); }
    }
    let (mu, radius) = constants.ok_or("there is no radius of the Earth")?;
    let mut table = table.filter(|_| found).ok_or("there are no coefficients")?;
    if let Some((degree, order)) = drifts {
        if degree > table.degree || order > table.order { return Err("there are drifts of coefficients that the last table does not have".into()); }
        // those of a table before are zero in the last one
        if table.drifts.is_empty() { table.drifts = vec![[f64::NAN; 2]; table.values.len()]; }
        for n in 0..=degree { for m in 0..=n.min(order) { let d = &mut table.drifts[index(n, m)]; if d[0].is_nan() { *d = [0.0; 2]; } } }
    }
    table.finish(mu, radius, wanted.missing)
}

/// A number with at most one digit before its point and two in its exponent, and the text after it, which may be another number.
fn real(text: &str) -> Option<(f64, &str)> {
    let text = text.trim_start_matches(blank);
    let end = text.find(['e', 'E', 'd', 'D'])? + 4;
    let (own, rest) = (text.get(..end)?, &text[end..]);
    let digits = |t: &str| t.bytes().all(|c| c.is_ascii_digit());
    let (before, after) = own[..end - 4].split_once('.')?;
    let before = before.strip_prefix(['+', '-']).unwrap_or(before);
    let well_formed = before.len() < 2 && digits(before) && !after.is_empty() && digits(after) && own[end - 3..].starts_with(['+', '-']) && digits(&own[end - 2..]);
    Some((number(own).filter(|_| well_formed)?, rest))
}

/// A number without a sign.
fn count(text: &str) -> Option<i32> { text.parse().ok().filter(|_| text.bytes().all(|c| c.is_ascii_digit())) }

fn grgs<'a>(lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted) -> Outcome<GravityFile> {
    let (mut constants, mut reference, mut table, mut found) = ((f64::NAN, f64::NAN), None, None, false);
    let mut twice = false;
    // the degree of a file that is too short for its coefficients, and those that it has: a table for all of them could take all memory
    let (mut short, mut few) = (None, std::collections::HashMap::new());
    for (n, line) in lines {
        let words = || words(line);
        let mut read = || -> Option<()> {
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
                    if zeros.is_empty() || zeros.bytes().any(|c| c != b'0') { return None; }
                    reference = Some(noon(count(year)?, 1, 1)?);
                }
                5 => {
                    let words = words();
                    let ["MAXIMAL", "DEGREE", ":", found, ..] = words[..] else { return None };
                    // something must follow, if only a blank
                    if words.len() == 4 && !line.ends_with(blank) { return None; }
                    let found = count(found)? as usize;
                    table = wanted.table(found).map(|t| Table { reference, ..t });
                    if table.is_none() { short = Some(found.min(wanted.degree)); }
                }
                6 => (words().join(" ").trim_end_matches(" LIB") == "L M DOT CBAR SBAR SIGMA C SIGMA S" && ["SIGMA C", "SIGMA S"].iter().all(|s| line.contains(s))).then_some(())?,
                _ => {
                    let (at, dot) = (|a, b| count(line.get(a..b)?.trim_matches(' ')), line.get(6..9)?);
                    if dot != "DOT" && dot != "   " { return None; }
                    let (c, rest) = real(&line[9..])?;
                    let (s, rest) = real(rest)?;
                    // two uncertainties, and maybe a number
                    let rest = real(real(rest)?.1)?.1;
                    if !rest.is_empty() && !rest.starts_with(blank) || !rest.trim_matches(blank).bytes().all(|c| c.is_ascii_digit()) { return None; }
                    found = true;
                    let (degree, order) = match &table { Some(table) => (table.degree, table.order), None => (short?, wanted.order) };
                    let Some((n, m)) = super::wanted(at(0, 3)?, at(3, 6)?, degree, order) else { return Some(()) };
                    twice = match &mut table {
                        Some(table) => table.add(n, m, [c, s], dot == "DOT").is_none(),
                        None => few.insert((n, m, dot == "DOT"), [c, s]).is_some_and(|before| !is_free(before)),
                    };
                }
            }
            Some(())
        };
        read().ok_or_else(|| cannot_read(n, line))?;
        if twice { return Err(format!("the coefficient in line {n} is there twice")); }
    }
    if short.is_some() { return Err("the file is too short for its coefficients".into()); }
    table.filter(|_| found).ok_or("there are no coefficients")?.finish(constants.0, constants.1, wanted.missing)
}

fn egm<'a>(lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted) -> Outcome<Table> {
    let mut rows: Vec<(usize, usize, [f64; 2])> = Vec::new();
    for (n, line) in lines.filter(|l| length(l.1) >= 15) {
        let mut read = || {
            let [n, m, c, s, _, _] = words(line)[..] else { return None };
            let [n, m] = [n, m].map(|x| x.parse::<i32>().ok().and_then(|x| usize::try_from(x).ok()));
            let (n, m) = (n?, m?);
            if n > wanted.degree || m > wanted.order { return Some(()); }
            // Orekit makes room for such a coefficient until there is no memory left
            if m > n { return None; }
            rows.push((n, m, [number(c)?, number(s)?]));
            Some(())
        };
        read().ok_or_else(|| cannot_read(n, line))?;
    }
    let largest = rows.iter().fold((0, 0), |a, r| (a.0.max(r.0), a.1.max(r.1)));
    if rows.is_empty() { return Err("there are no coefficients".into()); }
    let mut table = Wanted { order: largest.1, ..wanted }.table(largest.0).ok_or("coefficients are missing")?;
    for (n, m, cs) in rows { table.add(n, m, cs, false).ok_or_else(|| format!("coefficient {n}, {m} is there twice"))?; }
    Ok(table)
}

/// Such files are read as a whole: also a coefficient that is not wanted must be there.
fn sha<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, wanted: Wanted, how: &mut Reading) -> Outcome<GravityFile> {
    let Some((n, header)) = lines.next() else {
        if !wanted.missing { return Err("the file is empty".into()); }
        // Orekit has room for this degree before it reads anything
        how.must(0, "the file is empty")?;
        return Table::new(wanted.degree.min(120), wanted.order.min(120)).finish(f64::NAN, f64::NAN, true);
    };
    let value = |t: &str| real(t).filter(|(_, rest)| rest.is_empty() && !t.contains(['d', 'D'])).map(|v| v.0);
    let read = || {
        let [mu, radius, found, orders] = words(header)[..] else { return None };
        Some((value(mu)?, value(radius)?, count(found)? as usize, count(orders)? as usize))
    };
    // Orekit reads an order one above the degree, and fails with larger ones
    let (mu, radius, found, orders) = read().filter(|r| r.2 > 0 && r.3 > 0 && r.3 <= r.2 + 1 && fits(r.2, r.3, wanted.bytes, wanted.missing)).ok_or_else(|| cannot_read(n, header))?;
    let mut table = Table::new(found, orders);
    for (n, m, c) in [(0, 0, 1.0), (1, 0, 0.0), (1, 1, 0.0)] { table.add(n, m, [c, 0.0], false); }
    for (n, line) in lines {
        let mut read = || {
            let [n, m, c, s, error_c, error_s] = words(line)[..] else { return None };
            let (n, m) = table.wanted(count(n)?, count(m)?)?;
            value(error_c).and(value(error_s))?;
            table.add(n, m, [value(c)?, value(s)?], false)
        };
        read().ok_or_else(|| cannot_read(n, line))?;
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
