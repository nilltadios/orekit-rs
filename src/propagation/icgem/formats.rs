//! Gravity field files in the SHM format of GFZ, the GRGS format, and those of the EGM and SHA models.
use super::{index, number, GravityFile, Term, Varying};
use crate::propagation::normalization::factors;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_YEAR};

type Outcome<T = ()> = Result<T, String>;

/// More than any file has: a damaged number must not take all memory.
const LARGEST: usize = 20_000;

/// Formats besides ICGEM.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GravityFormat {
    Shm,
    Grgs,
    /// Such a file does not say which radius and mu it is for: here those of the EGM96 model.
    Egm,
    /// The same with the constants of WGS 84.
    EgmWgs84,
    Sha,
}

/// Coefficients (C, S) by `index` with NaN where there is none, and drifts per year since a date. They are normalized unless `plain`.
struct Table { degree: usize, order: usize, plain: bool, values: Vec<[f64; 2]>, drifts: Vec<[f64; 2]>, reference: Option<Epoch> }

impl Table {
    fn new(degree: usize, order: usize) -> Self { Self { degree, order: order.min(degree), plain: false, values: vec![[f64::NAN; 2]; index(degree + 1, 0)], drifts: Vec::new(), reference: None } }

    /// Whether to read a coefficient; nothing if there is no such one.
    fn wants(&self, n: usize, m: usize) -> Option<bool> { (m <= n).then_some(n <= self.degree && m <= self.order) }

    /// Adds a coefficient or its drift, which must be wanted.
    fn add(&mut self, n: usize, m: usize, cs: [f64; 2], drift: bool) -> Option<()> {
        if drift && self.drifts.is_empty() { self.drifts = vec![[f64::NAN; 2]; self.values.len()]; }
        let place = &mut (if drift { &mut self.drifts } else { &mut self.values })[index(n, m)];
        // a zero may be given again
        if !place[0].is_nan() && *place != [0.0; 2] { return None; }
        *place = cs;
        Some(())
    }

    fn finish(self, mu: f64, radius: f64) -> Outcome<GravityFile> {
        let Self { degree, order, plain, mut values, drifts, reference } = self;
        for n in 2..=degree {
            for m in 0..=n.min(order) { if values[index(n, m)][0].is_nan() { return Err(format!("coefficient {n}, {m} is missing")); } }
        }
        let factors = if plain { factors(degree, order).ok_or("coefficients of such a degree need normalization")?.into_iter().enumerate().flat_map(|(n, mut row)| { row.resize(n + 1, 1.0); row }).collect() }
            else { vec![1.0; values.len()] };
        for (cs, f) in values.iter_mut().zip(&factors) { *cs = cs.map(|c| c * (1.0 / f)); }
        let mut varying = Vec::new();
        for (i, drift) in drifts.into_iter().enumerate().filter(|(_, d)| !d[0].is_nan()) {
            let base = std::mem::replace(&mut values[i], [0.0; 2]);
            let term = |cs, reference| vec![Term { cs, reference, span: None, rate: 0.0 }];
            varying.push((i, Varying { base: term(base, reference), trend: term(drift.map(|d| d * (1.0 / JULIAN_YEAR / factors[i])), None), ..Varying::default() }));
        }
        Ok(GravityFile { mu, radius, degree, order, constant: values, varying })
    }
}

fn noon(year: i32, month: i32, day: i32) -> Option<Epoch> { Some(Scale::Tt.to_epoch(&DateTime { date: Date::new(year, month, day)?, hour: 12, minute: 0, second: TimeOffset::ZERO })) }

impl GravityFile {
    /// Reads coefficients up to `degree` and `order`, or as many as the file has.
    pub fn parse_as(format: GravityFormat, text: &[u8], degree: usize, order: usize) -> Outcome<Self> {
        let text = String::from_utf8_lossy(text);
        let lines = text.lines().enumerate().map(|(i, line)| (i + 1, line));
        match format {
            GravityFormat::Shm => shm(lines, degree, order),
            GravityFormat::Grgs => grgs(lines, degree, order),
            GravityFormat::Egm => egm(lines, degree, order)?.finish(3.986004415e14, 6378136.3),
            GravityFormat::EgmWgs84 => egm(lines, degree, order)?.finish(3.986004418e14, 6378137.0),
            GravityFormat::Sha => sha(lines, degree, order),
        }
    }
}

fn cannot_read(n: usize, line: &str) -> String { format!("cannot read line {n}: {}", line.trim_end()) }

fn shm<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, degree: usize, order: usize) -> Outcome<GravityFile> {
    let first = lines.next().map_or("", |l| l.1);
    if !first.starts_with("FIRST ") || first.get(49..56) != Some("SHM    ") { return Err("not a gravity field file in SHM format".into()); }
    let (mut constants, mut table) = (None, None);
    for (n, line) in lines.filter(|l| l.1.len() >= 6) {
        let tab: Vec<&str> = if line.starts_with(char::is_whitespace) { continue } else { line.split_whitespace().collect() };
        let mut read = || -> Option<()> {
            match tab[0] {
                "EARTH" => constants = Some((number(tab.get(1)?)?, number(tab.get(2)?)?)),
                "SHM" => {
                    if table.is_some() { return None; }
                    table = Some(Table { plain: !line.to_lowercase().contains("fully normalized"), ..Table::new(degree.min(tab.get(1)?.parse().ok()?), order) });
                }
                "GRCOF2" | "GRCOEF" | "GRDOTA" => {
                    let (table, drift) = (table.as_mut()?, tab[0] == "GRDOTA");
                    let (n, m) = (tab.get(1)?.parse().ok()?, tab.get(2)?.parse().ok()?);
                    if !table.wants(n, m)? { return Some(()); }
                    table.add(n, m, [number(tab.get(3)?)?, number(tab.get(4)?)?], drift)?;
                    if drift {
                        let part = |a, b| tab.get(7)?.get(a..b)?.parse::<i32>().ok();
                        let date = noon(part(0, 4)?, part(4, 6)?, part(6, 8)?)?;
                        if *table.reference.get_or_insert(date) != date { return None; }
                    }
                }
                _ => {}
            }
            Some(())
        };
        read().ok_or_else(|| cannot_read(n, line))?;
    }
    let (mu, radius) = constants.ok_or("there is no radius of the Earth")?;
    table.ok_or("there are no coefficients")?.finish(mu, radius)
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

/// What Orekit takes for a blank in files in GRGS and SHA format.
fn blank(c: char) -> bool { c.is_ascii() && c.is_whitespace() }

fn words(line: &str) -> Vec<&str> { line.split(blank).filter(|word| !word.is_empty()).collect() }

/// A number without a sign.
fn count<T: std::str::FromStr>(text: &str) -> Option<T> { text.parse().ok().filter(|_| text.bytes().all(|c| c.is_ascii_digit())) }

fn grgs<'a>(lines: impl Iterator<Item = (usize, &'a str)>, degree: usize, order: usize) -> Outcome<GravityFile> {
    let (mut constants, mut reference, mut table) = ((f64::NAN, f64::NAN), None, None);
    for (n, line) in lines {
        let mut read = || -> Option<()> {
            match n {
                1 => line.trim_start_matches(blank).starts_with("FIELD - ").then_some(())?,
                2 => (line.starts_with(blank) && words(line) == ["AE", "1/F", "GM", "OMEGA"]).then_some(())?,
                3 => {
                    let (radius, rest) = real(line)?;
                    let (mu, rest) = real(real(rest)?.1)?;
                    if !real(rest)?.1.trim_matches(blank).is_empty() { return None; }
                    constants = (mu, radius);
                }
                4 => {
                    let ["REFERENCE", "DATE", ":", year] = words(line)[..] else { return None };
                    let (year, zeros) = year.split_once('.')?;
                    if zeros.is_empty() || zeros.bytes().any(|c| c != b'0') { return None; }
                    reference = Some(noon(count(year)?, 1, 1)?);
                }
                5 => {
                    let words = words(line);
                    let ["MAXIMAL", "DEGREE", ":", found, ..] = words[..] else { return None };
                    // something must follow, if only a blank
                    if words.len() == 4 && !line.ends_with(blank) { return None; }
                    table = Some(Table { reference, ..Table::new(degree.min(count(found)?), order) });
                }
                6 => {
                    // any blanks between the columns, but one space within a name
                    let (names, words) = (["L", "M", "DOT", "CBAR", "SBAR", "SIGMA", "C", "SIGMA", "S", "LIB"], words(line));
                    let spaced = ["SIGMA C", "SIGMA S"].iter().all(|name| line.contains(name));
                    (spaced && (words == names || words == names[..9])).then_some(())?
                }
                _ => {
                    let (at, dot) = (|a, b| count::<usize>(line.get(a..b)?.trim_matches(' ')), line.get(6..9)?);
                    if dot != "DOT" && dot != "   " { return None; }
                    let (c, rest) = real(&line[9..])?;
                    let (s, rest) = real(rest)?;
                    // two uncertainties, and maybe a number
                    let rest = real(real(rest)?.1)?.1;
                    if !rest.is_empty() && !rest.starts_with(blank) || !rest.trim_matches(blank).bytes().all(|c| c.is_ascii_digit()) { return None; }
                    let (table, n, m) = (table.as_mut()?, at(0, 3)?, at(3, 6)?);
                    if table.wants(n, m)? { table.add(n, m, [c, s], dot == "DOT")?; }
                }
            }
            Some(())
        };
        read().ok_or_else(|| cannot_read(n, line))?;
    }
    table.ok_or("there are no coefficients")?.finish(constants.0, constants.1)
}

fn egm<'a>(lines: impl Iterator<Item = (usize, &'a str)>, degree: usize, order: usize) -> Outcome<Table> {
    let mut rows: Vec<(usize, usize, [f64; 2])> = Vec::new();
    for (n, line) in lines.filter(|l| l.1.len() >= 15) {
        let tab: Vec<&str> = line.split_whitespace().collect();
        let mut read = || {
            let [n, m, c, s, _, _] = tab[..] else { return None };
            let (n, m) = (n.parse().ok()?, m.parse().ok()?);
            if m > n { return None; }
            if n <= degree && m <= order { rows.push((n, m, [number(c)?, number(s)?])); }
            Some(())
        };
        read().ok_or_else(|| cannot_read(n, line))?;
    }
    let largest = rows.iter().fold((0, 0), |a, r| (a.0.max(r.0), a.1.max(r.1)));
    if rows.is_empty() { return Err("there are no coefficients".into()); }
    let mut table = Table::new(largest.0, largest.1);
    for (n, m, cs) in rows { table.add(n, m, cs, false).ok_or_else(|| format!("coefficient {n}, {m} is there twice"))?; }
    Ok(table)
}

/// Such files are read as a whole: also a coefficient that is not wanted must be there.
fn sha<'a>(mut lines: impl Iterator<Item = (usize, &'a str)>, degree: usize, order: usize) -> Outcome<GravityFile> {
    let (n, header) = lines.next().ok_or("the file is empty")?;
    let value = |t: &str| real(t).filter(|(_, rest)| rest.is_empty() && !t.contains(['d', 'D'])).map(|v| v.0);
    let read = || {
        let [mu, radius, found, orders] = words(header)[..] else { return None };
        Some((value(mu)?, value(radius)?, count::<usize>(found)?, count::<usize>(orders)?))
    };
    let (mu, radius, found, orders) = read().filter(|r| r.2 > 0 && r.2 <= LARGEST && r.3 > 0 && r.3 <= r.2 + 1).ok_or_else(|| cannot_read(n, header))?;
    let mut table = Table::new(found, orders);
    for (n, m, c) in [(0, 0, 1.0), (1, 0, 0.0), (1, 1, 0.0)] { table.add(n, m, [c, 0.0], false); }
    for (n, line) in lines {
        let mut read = || {
            let [n, m, c, s, error_c, error_s] = words(line)[..] else { return None };
            let (n, m) = (count(n)?, count(m)?);
            if value(error_c).and(value(error_s)).is_none() || !table.wants(n, m)? { return None; }
            table.add(n, m, [value(c)?, value(s)?], false)
        };
        read().ok_or_else(|| cannot_read(n, line))?;
    }
    let file = table.finish(mu, radius)?;
    Ok(GravityFile { degree: found.min(degree), order: orders.min(found).min(order).min(degree), ..file })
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
