//! Gravity field files in ICGEM format, versions 1.0 and 2.0, and in some others, with fully normalised coefficients.
mod formats;
pub use formats::GravityFormat;
use super::Gravity;
use crate::math::fast::{sin_cos, TWO_PI};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_YEAR};

/// Contents of a file, up to a chosen degree and order.
#[derive(Clone)]
pub struct GravityFile {
    pub mu: f64,
    /// Reference radius (m).
    pub radius: f64,
    pub degree: usize,
    pub order: usize,
    /// (C, S) by `index`, NaN where the file has none.
    constant: Vec<[f64; 2]>,
    varying: Vec<(usize, Varying)>,
    /// Drifts per year by `index`, if they come from a table.
    drifts: Vec<[f64; 2]>,
    /// Whether the coefficients are normalized, as they were in the file.
    normalized: bool,
}

/// The time-varying part of one coefficient: base + drift + annual and other periodic terms.
#[derive(Clone, Default)]
struct Varying { base: Vec<Term>, trend: Vec<Term>, cos: Vec<Term>, sin: Vec<Term> }

/// Contribution (C, S), valid from `from` up to but not including `to`; `rate` is the angular rate of periodic terms.
#[derive(Clone)]
struct Term { cs: [f64; 2], reference: Option<Epoch>, span: Option<(Epoch, Epoch)>, rate: f64 }

impl Term {
    fn holds(&self, date: Epoch) -> bool { self.span.is_none_or(|(a, b)| a <= date && date < b) }
}

fn index(n: usize, m: usize) -> usize { n * (n + 1) / 2 + m }

/// Degree and order.
fn place(i: usize) -> (usize, usize) { let n = (0..).find(|n| index(n + 1, 0) > i).unwrap(); (n, i - index(n, 0)) }

fn number(s: &str) -> Option<f64> { s.replace(['D', 'd'], "E").parse().ok() }

/// yyyymmdd (meaning noon) or yyyymmdd.hhmm, in terrestrial time.
fn date(s: &str) -> Option<Epoch> {
    let int = |a: usize, b: usize| s.get(a..b)?.parse::<i32>().ok();
    let day = Date::new(int(0, 4)?, int(4, 6)?, int(6, 8)?)?;
    let (hour, minute) = if s.len() > 8 { (int(9, 11)?, int(11, 13)?) } else { (12, 0) };
    // 60 minutes occur, but nothing after the end of the day
    if hour * 60 + minute > 24 * 60 { return None; }
    Some(Scale::Tt.to_epoch(&DateTime { date: day, hour, minute, second: TimeOffset::ZERO }))
}

impl GravityFile {
    /// Reads coefficients up to `degree` and `order`, or as many as the file has.
    pub fn parse(text: &[u8], degree: usize, order: usize) -> Result<Self, String> {
        let mut file = Self { mu: f64::NAN, radius: f64::NAN, degree, order, constant: Vec::new(), varying: Vec::new(), drifts: Vec::new(), normalized: true };
        let (mut version, mut sigmas, mut in_header, mut empty) = (1.0, None, true, true);
        // which entry of `varying` holds a coefficient
        let mut slots = Vec::new();
        let mut rates: Vec<f64> = Vec::new();
        for (i, line) in text.split(|&b| b == b'\n').enumerate() {
            // headers may hold names in any encoding
            let line = String::from_utf8_lossy(line);
            let tab: Vec<&str> = line.split_whitespace().collect();
            let Some(&key) = tab.first() else { continue };
            let ok = if in_header { file.header(&tab, &mut version, &mut sigmas, &mut in_header, &mut slots) } else {
                match key {
                    "gfc" | "gfct" | "dot" | "trnd" | "asin" | "acos" => { empty = false; file.coefficient(&tab, version, sigmas.unwrap_or(0), &mut slots, &mut rates) }
                    _ => Some(()),
                }
            };
            ok.ok_or_else(|| format!("cannot read line {}: {}", i + 1, line.trim_end()))?;
        }
        if in_header || empty || sigmas.is_none() || file.constant.is_empty() || file.mu.is_nan() || file.radius.is_nan() {
            return Err("not a complete ICGEM gravity field file".into());
        }
        for n in 2..=file.degree {
            for m in 0..=n.min(file.order) {
                if file.constant[index(n, m)][0].is_nan() && slots[index(n, m)] == usize::MAX { return Err(format!("coefficient {n}, {m} is missing")); }
            }
        }
        Ok(file)
    }

    fn header(&mut self, tab: &[&str], version: &mut f64, sigmas: &mut Option<usize>, in_header: &mut bool, slots: &mut Vec<usize>) -> Option<()> {
        if tab[0] == "end_of_head" { *in_header = false; }
        let Some(&value) = tab.get(1) else { return Some(()) };
        match tab[0] {
            "format" => {
                let digits = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit());
                *version = value.strip_prefix("icgem").filter(|v| v.split_once('.').is_some_and(|(a, b)| digits(a) && digits(b)))?.parse().ok()?;
                if *version > 2.0 { return None; }
            }
            "product_type" if value != "gravity_field" => return None,
            "tide_system" if !matches!(value, "zero_tide" | "tide_free" | "unknown") => return None,
            "norm" if value != "fully_normalized" => return None,
            "radius" => self.radius = number(value)?,
            "max_degree" => {
                self.degree = self.degree.min(value.parse().ok()?);
                self.order = self.order.min(self.degree);
                self.constant = vec![[f64::NAN; 2]; index(self.degree + 1, 0)];
                *slots = vec![usize::MAX; self.constant.len()];
            }
            "errors" => *sigmas = Some(match value.to_lowercase().as_str() {
                "no" => 0, "calibrated" | "formal" => 2, "calibrated_and_formal" => 4, _ => return None,
            }),
            k if k.ends_with("gravity_constant") => self.mu = number(value)?,
            _ => {}
        }
        Some(())
    }

    fn coefficient(&mut self, tab: &[&str], version: f64, sigmas: usize, slots: &mut [usize], rates: &mut Vec<f64>) -> Option<()> {
        let (n, m): (usize, usize) = (tab.get(1)?.parse().ok()?, tab.get(2)?.parse().ok()?);
        if n > self.degree || m > self.order { return Some(()); }
        if m > n || slots.is_empty() { return None; }
        let i = index(n, m);
        let cs = [number(tab.get(3)?)?, number(tab.get(4)?)?];
        if tab[0] == "gfc" {
            if !self.constant[i][0].is_nan() && self.constant[i] != [0.0; 2] { return None; }
            self.constant[i] = cs;
            return Some(());
        }
        let extra = &tab[(5 + sigmas).min(tab.len())..];
        let span = if version < 2.0 { None } else { Some((date(extra.first()?)?, date(extra.get(1)?)?)).filter(|(a, b)| a < b) };
        if version >= 2.0 && (span.is_none() || tab[0] == "dot") { return None; }
        let start = span.map(|s| s.0);
        if tab[0] == "gfct" {
            if slots[i] == usize::MAX {
                slots[i] = self.varying.len();
                self.varying.push((i, Varying::default()));
            }
            self.constant[i] = [0.0; 2];
            let v = &mut self.varying[slots[i]].1;
            // one value at a time
            let overlaps = |t: &Term| match (t.span, span) { (Some(a), Some(b)) => a.0 < b.1 && b.0 < a.1, _ => true };
            if v.base.iter().any(overlaps) { return None; }
            // one date holds for a whole file without spans, so all values before have that of the first
            let reference = match start { Some(start) => start, None => date(extra.first()?)? };
            if start.is_none() && self.varying[0].1.base.first().is_some_and(|t| t.reference != Some(reference)) { return None; }
            self.varying[slots[i]].1.base.push(Term { cs, reference: Some(reference), span, rate: 0.0 });
            return Some(());
        }
        let v = &mut self.varying.get_mut(slots[i])?.1;
        // the rest changes values that must be there all the time
        if let Some((mut at, end)) = span { while at < end { at = v.base.iter().find(|t| t.holds(at))?.span?.1; } }
        if tab[0] == "trnd" || tab[0] == "dot" {
            v.trend.push(Term { cs: cs.map(|x| x / JULIAN_YEAR), reference: None, span, rate: 0.0 });
            return Some(());
        }
        let period = number(extra.get(if version < 2.0 { 0 } else { 2 })?)? * JULIAN_YEAR;
        let rate = TWO_PI / period;
        // periods that agree to the last bit but one count as the same
        let rate = rates.iter().copied().find(|r| r.to_bits().abs_diff(rate.to_bits()) <= 1).unwrap_or_else(|| { rates.push(rate); rate });
        let term = Term { cs, reference: start, span, rate };
        if tab[0] == "acos" { v.cos.push(term) } else { v.sin.push(term) }
        Some(())
    }

    /// (C, S) by degree and order as they are at `date`, or an error if the file does not cover it.
    pub fn at(&self, date: Epoch) -> Result<impl Fn(usize, usize) -> [f64; 2] + use<>, String> {
        let mut now = self.constant.clone();
        self.changed(date, |_| true, |i, cs| now[i] = cs)?;
        Ok(move |n, m| now[index(n, m)])
    }

    /// The part of a coefficient (C, S) that does not change, which is nothing if the other part is not.
    pub(crate) fn constant(&self, n: usize, m: usize) -> [f64; 2] { self.constant[index(n, m)] }

    /// Whether there are coefficients that change with time.
    pub fn is_varying(&self) -> bool { !self.varying.is_empty() }

    /// The field without normalization, as `GravityFields.getUnnormalizedProvider` gives it for this file. An error if the file has none, or if the degree is too high.
    pub fn plain(mut self) -> Result<Self, String> {
        if !self.normalized { return Err("the coefficients of this file are not normalized".into()); }
        let factors = super::normalization::factors(self.degree, self.order).ok_or("coefficients of such a degree need normalization")?;
        let of = |i: usize| { let (n, m) = place(i); factors[n].get(m).copied().unwrap_or(1.0) };
        for (i, cs) in self.constant.iter_mut().enumerate() { let f = of(i); *cs = cs.map(|x| x * f); }
        for (i, v) in &mut self.varying {
            let f = of(*i);
            for t in v.base.iter_mut().chain(&mut v.trend).chain(&mut v.cos).chain(&mut v.sin) { t.cs = t.cs.map(|x| f * x); }
            // Orekit puts the year and the factor together first
            if let Some(drift) = self.drifts.get(*i) { for t in &mut v.trend { t.cs = drift.map(|d| d * (1.0 / JULIAN_YEAR * f)); } }
        }
        self.normalized = false;
        Ok(self)
    }

    /// Gives degree, order and value (C, S) of all coefficients that change with time and are wanted, as they are at `date`.
    pub(crate) fn varying_at(&self, date: Epoch, wanted: impl Fn(usize, usize) -> bool, mut put: impl FnMut(usize, usize, [f64; 2])) -> Result<(), String> {
        self.changed(date, |i| { let (n, m) = place(i); wanted(n, m) }, |i, cs| { let (n, m) = place(i); put(n, m, cs) })
    }

    fn changed(&self, date: Epoch, wanted: impl Fn(usize) -> bool, mut put: impl FnMut(usize, [f64; 2])) -> Result<(), String> {
        // the terms share a few dates and rates
        let mut times: Vec<(Epoch, f64)> = Vec::new();
        let mut waves: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for (i, v) in self.varying.iter().filter(|v| wanted(v.0)) {
            let base = v.base.iter().find(|t| t.holds(date)).ok_or("the gravity field file does not cover this date")?;
            let mut since = |t: &Term| {
                let reference = t.reference.or(base.reference).unwrap();
                times.iter().find(|x| x.0 == reference).map(|x| x.1).unwrap_or_else(|| { let s = date.since(reference); times.push((reference, s)); s })
            };
            let mut cs = base.cs;
            // a later trend replaces an earlier one
            if let Some(t) = v.trend.iter().rev().find(|t| t.holds(date)) {
                for k in 0..2 { cs[k] += since(base) * t.cs[k]; }
            }
            for (terms, pick) in [(&v.cos, 1), (&v.sin, 0)] {
                for t in terms.iter().filter(|t| t.holds(date)) {
                    let of = [since(t), t.rate];
                    let wave = waves.iter().find(|w| w.0 == of).map(|w| w.1).unwrap_or_else(|| { let w = sin_cos(of[0] * of[1]).into(); waves.push((of, w)); w })[pick];
                    for k in 0..2 { cs[k] += t.cs[k] * wave; }
                }
            }
            put(*i, std::array::from_fn(|k| self.constant[*i][k] + cs[k]));
        }
        Ok(())
    }

    /// The field as it is at `date`.
    pub fn gravity(&self, date: Epoch) -> Result<Gravity, String> {
        Ok(Gravity::new(self.degree, self.order, self.radius, self.mu, self.at(date)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "product_type gravity_field\nformat icgem2.0\nearth_gravity_constant 0.3986004415E+15\nradius 0.6378136460E+07\n\
        max_degree 2\nerrors no\nnorm fully_normalized\nend_of_head\ngfc 2 1 0.0 0.0\ngfc 2 2 2.4D-06 -1.4e-06\n";

    #[test]
    fn terms_apply_only_within_their_dates() {
        let text = format!("{HEAD}gfct 2 0 -4.8e-4 0 20000101.0000 20050101.0000\ngfct 2 0 -4.9e-4 0 20050101.0000 20100101.0000\n\
            trnd 2 0 1e-11 0 20000101.0000 20050101.0000\nasin 2 0 1e-10 0 20000101.0000 20100101.0000 1.0\n");
        let file = GravityFile::parse(text.as_bytes(), 99, 99).unwrap();
        let start = date("20000101.0000").unwrap();
        let c20 = |years: f64| file.at(start.shifted(years * JULIAN_YEAR)).map(|f| f(2, 0)[0]);
        assert!((c20(0.25).unwrap() - (-4.8e-4 + 0.25e-11 + 1e-10)).abs() < 1e-18);
        assert!((c20(6.25).unwrap() - (-4.9e-4 + 1e-10)).abs() < 1e-18);
        assert!(c20(11.0).is_err() && c20(-1.0).is_err());
        assert_eq!(file.at(start).unwrap()(2, 2), [2.4e-6, -1.4e-6]);
    }

    #[test]
    fn missing_and_malformed_lines_are_errors() {
        assert!(GravityFile::parse(HEAD.as_bytes(), 9, 9).is_err());
        assert!(GravityFile::parse(format!("{HEAD}gfc 2 0 x 0\n").as_bytes(), 9, 9).is_err());
        assert!(GravityFile::parse(b"hello", 9, 9).is_err());
        // dates in the wrong order, which Orekit reads, but they change nothing or give wrong values
        let dated = |from: &str, to: &str| GravityFile::parse(format!("{HEAD}gfct 2 0 -4.8e-4 0 {from} {to}\n").as_bytes(), 9, 9);
        assert!(dated("20000101.0000", "20050101.0000").is_ok());
        assert!(dated("20050101.0000", "20000101.0000").is_err() && dated("20000101.0000", "20000101.0000").is_err());
    }
}
