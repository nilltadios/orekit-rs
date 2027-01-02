//! Gravity field files in ICGEM format, versions 1.0 and 2.0, and in some others. Coefficients without normalization get it, as from Orekit.
//!
//! Of several tables in a file in SHM format, Orekit gives only the last one, but with the reference date of the first and zero for drifts that only the ones before have. If coefficients may be missing,
//! an empty file in SHA format gives a field of zeros without a radius. Such files are refused, or read like Orekit with [`GravityFile::read`]. All other files that Orekit reads are read, and coefficients that a file does not have can be zero, also as in Orekit.
mod formats;
mod limited;
pub use formats::GravityFormat;
pub use limited::TideSystem;
use super::Gravity;
use crate::errors::{Error, Orekit, Part as Of};
use crate::gnss::{header::as_java, Lines};
use crate::math::fast::{sin_cos, TWO_PI};
use crate::reading::Reading;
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
    varying: Varying,
    /// Drifts per year by `index`, if they come from a table.
    drifts: Vec<[f64; 2]>,
    /// Whether the coefficients were normalized in the file.
    normalized: bool,
    /// What the file says about the permanent tide. The files of EGM models say nothing, see [`TideSystem::of_egm`].
    pub tides: TideSystem,
}

/// The time-varying parts of coefficients: `containers` holds for each time which `parts` the coefficients have then, by `index`. Several containers may have the same part.
#[derive(Clone, Default)]
struct Varying { spans: Option<Spans>, containers: Vec<Vec<Option<usize>>>, parts: Vec<Part> }

/// The time-varying part of one coefficient (C, S): base + drift + annual and other periodic terms.
#[derive(Clone)]
struct Part { base: [f64; 2], reference: Epoch, trend: [f64; 2], cos: Vec<Wave>, sin: Vec<Wave> }

#[derive(Clone)]
struct Wave { cs: [f64; 2], reference: Epoch, rate: f64 }

impl Part {
    fn new(base: [f64; 2], reference: Epoch) -> Self { Self { base, reference, trend: [0.0; 2], cos: Vec::new(), sin: Vec::new() } }
}

/// Where spans of time begin, in order, and which container holds in each, if any; the first begins before all dates. It changes step by step as Orekit's `TimeSpanMap` does,
/// because values of ICGEM 2.0 files depend on that: a span may get a copy of its neighbour, and a search goes on from the span of the last one, which counts if dates are not in order.
#[derive(Clone)]
struct Spans { list: Vec<(Option<Epoch>, Option<usize>)>, last: usize }

impl Spans {
    fn new(container: Option<usize>) -> Self { Self { list: vec![(None, container)], last: 0 } }

    /// Whether a span ends at a date or before.
    fn ends_by(&self, span: usize, date: Epoch) -> bool { self.list.get(span + 1).is_some_and(|next| next.0 <= Some(date)) }

    fn find(&self, date: Epoch) -> usize {
        let mut span = self.last;
        while self.list[span].0 > Some(date) { span -= 1; }
        while self.ends_by(span, date) { span += 1; }
        span
    }

    /// The container holds from the start of a span until a date in it.
    fn before(&mut self, container: usize, date: Epoch) {
        self.last = self.find(date);
        let start = self.list[self.last].0.replace(date);
        self.list.insert(self.last, (start, Some(container)));
    }

    /// The container holds from a date until the end of the span. That of a span which starts then is replaced.
    fn after(&mut self, container: usize, date: Epoch) {
        self.last = self.find(date);
        if self.list[self.last].0 != Some(date) {
            self.last += 1;
            self.list.insert(self.last, (Some(date), None));
        }
        self.list[self.last].1 = Some(container);
    }

    fn between(&mut self, container: usize, from: Epoch, to: Epoch) {
        let first = self.find(from);
        let mut end = first;
        while self.ends_by(end, to) { end += 1; }
        let rest = (Some(to), self.list[end].1);
        self.last = if self.list[first].0 == Some(from) { first } else { first + 1 };
        self.list.splice(self.last..=end, [(Some(from), Some(container)), rest]);
    }
}

impl Varying {
    fn copy(&mut self, container: Option<usize>, size: usize) -> usize {
        self.containers.push(container.map_or_else(|| vec![None; size], |c| self.containers[c].clone()));
        self.containers.len() - 1
    }

    /// The containers that hold from one date to another, after the spans have been split there, as `ICGEMFormatReader.getActive` does it. There is none where nothing has a value.
    fn active(&mut self, from: Epoch, to: Epoch, size: usize) -> Option<Vec<Option<usize>>> {
        let mut spans = self.spans.take()?;
        spans.last = spans.find(from);
        let (start, container) = spans.list[spans.last];
        if start < Some(from) {
            if spans.list.get(spans.last + 1).is_some_and(|next| next.0 < Some(to)) { spans.after(self.copy(container, size), from); }
            else if container.is_none() { spans.between(self.copy(None, size), from, to); }
            else {
                // this also replaces a span that starts at the end of this one
                spans.after(self.copy(container, size), to);
                spans.after(self.copy(container, size), from);
            }
        }
        let (mut active, mut at) = (Vec::new(), spans.last);
        while spans.list[at].0 < Some(to) {
            if !spans.ends_by(at, to) { spans.before(self.copy(spans.list[at].1, size), to); }
            active.push(spans.list[at].1);
            at += 1;
        }
        self.spans = Some(spans);
        Some(active)
    }

    /// The spans with a container as Orekit takes them over for the values at a date.
    fn finish(mut self) -> Self {
        self.spans = self.spans.map(|all| {
            let mut spans = Spans::new(None);
            for (i, &(start, container)) in all.list.iter().enumerate() {
                let Some(container) = container else { continue };
                match (start, all.list.get(i + 1)) {
                    (None, _) => spans = Spans::new(Some(container)),
                    (Some(from), Some(next)) => spans.between(container, from, next.0.unwrap()),
                    (Some(from), None) => {
                        spans.last = spans.find(from);
                        spans.list.truncate(spans.last + 1);
                        spans.after(container, from);
                    }
                }
            }
            spans
        });
        self
    }
}

/// An error if a coefficient is missing, unless they may be.
fn complete(values: &mut [[f64; 2]], degree: usize, order: usize, missing: bool) -> Result<(), Error> {
    if missing { for cs in values.iter_mut().filter(|cs| cs[0].is_nan()) { *cs = [0.0; 2]; } }
    first_missing(degree, order, |n, m| values[index(n, m)][0].is_nan()).map_or(Ok(()), Err)
}

/// The error for the first coefficient that is missing. Those of degree 0 and 1 may be.
fn first_missing(degree: usize, order: usize, missing: impl Fn(usize, usize) -> bool) -> Option<Error> {
    let (n, m) = (2..=degree).flat_map(|n| (0..=n.min(order)).map(move |m| (n, m))).find(|&(n, m)| missing(n, m))?;
    Some(Error::new(Orekit::MissingGravityFieldCoefficientInFile, ["C".into(), n.into(), m.into(), Of::File]))
}

/// The error for a coefficient that is there twice. Orekit gives the name of the file also where that of the coefficient should be.
#[cold]
fn twice(n: usize, m: usize) -> Error { Error::new(Orekit::DuplicatedGravityFieldCoefficientInFile, [Of::File, n.into(), m.into(), Of::File]) }

/// The error of a file that does not have all parts of its format, for which Orekit names its reader.
#[cold]
fn incomplete(reader: &'static str) -> Error { Error::new(Orekit::UnexpectedFileFormatErrorForLoader, [Of::File, reader.into()]) }

/// The error for a degree and order that a field does not have.
#[cold]
fn no_term(n: i32, m: i32, degree: i32, order: i32) -> Error { Error::new(Orekit::WrongDegreeOrOrder, [n.into(), m.into(), degree.into(), order.into()]) }

/// The error for a second date of reference.
#[cold]
fn other_date(known: Epoch, date: Epoch) -> Error { Error::new(Orekit::SeveralReferenceDatesInGravityField, [known.into(), date.into(), Of::File, date.since(known).into()]) }

/// A word of a line. Without it Java has an index that is too large.
fn word<'a>(tab: &[&'a str], k: usize, how: &mut Reading) -> Option<&'a str> { tab.get(k).copied().or_else(|| how.break_off(Error::unchecked("a line with too few words"))) }

/// Puts the value of a coefficient, C or S, where there is none yet or a zero.
fn put(place: &mut f64, value: f64, (n, m): (usize, usize), how: &mut Reading) -> Option<()> {
    if !place.is_nan() && *place != 0.0 { return how.fail(twice(n, m)); }
    *place = value;
    Some(())
}

fn index(n: usize, m: usize) -> usize { n * (n + 1) / 2 + m }

/// Degree and order.
fn place(i: usize) -> (usize, usize) { let n = (0..).find(|n| index(n + 1, 0) > i).unwrap(); (n, i - index(n, 0)) }

/// What Java takes for a blank.
fn blank(c: char) -> bool { c.is_ascii() && c.is_whitespace() }

fn words(line: &str) -> Vec<&str> { line.split(blank).filter(|word| !word.is_empty()).collect() }

/// Degree and order of a coefficient that is wanted. Orekit skips all others without a message, also those that do not exist.
fn wanted(n: i32, m: i32, degree: usize, order: usize) -> Option<(usize, usize)> {
    let (n, m) = (usize::try_from(n).ok()?, usize::try_from(m).ok()?);
    (m <= n && n <= degree && m <= order).then_some((n, m))
}

/// As Java reads it from the text in capitals, so that `NaN` is not a number.
fn number(s: &str) -> Option<f64> {
    if s.bytes().all(|b| b.is_ascii_digit() || b".+-eE".contains(&b)) { as_java(s) } else { as_java(&s.to_uppercase().replace('D', "E")) }
}

/// More than any file has: a damaged number must not take all memory.
const LARGEST: usize = 20_000;

/// Whether a file of so many bytes can have all coefficients (or need not), of which each takes a line.
fn fits(degree: usize, order: usize, bytes: usize, missing: bool) -> bool {
    let order = order.min(degree);
    degree <= LARGEST && (missing || index(order + 1, 0) + (degree - order) * (order + 1) <= bytes / 8 + 3)
}

/// The same, but small tables have room in any case: behind the header of a file that is too short may be a date that ends a search for files.
fn has_room(degree: usize, order: usize, bytes: usize, missing: bool) -> bool { fits(degree, order, bytes.max(800_000), missing) }

/// yyyymmdd (meaning noon) or yyyymmdd.hhmm, in terrestrial time. A date that does not exist ends a search for files, and so does one that is too short, but not one with something else than numbers.
fn date(s: &str, how: &mut Reading) -> Option<Epoch> {
    let mut int = |a: usize, b: usize| {
        if s.len() < b { return how.break_off(Error::unchecked(format!("the date {s}, which is too short"))); }
        s.get(a..b)?.parse::<i32>().ok()
    };
    let [year, month, day] = [int(0, 4)?, int(4, 6)?, int(6, 8)?];
    let day = Date::new(year, month, day);
    let time = if s.len() > 8 && day.is_ok() { int(9, 11)?.wrapping_mul(3600).wrapping_add(int(11, 13)?.wrapping_mul(60)) } else { 43200 };
    let day = match day { Ok(day) => day, Err(e) => return how.break_off(e) };
    if !(0..=86400).contains(&time) { return how.break_off(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [f64::from(time).into(), 0.into(), 86401.into()])); }
    // the end of the day is its last minute with a second more
    let (hour, minute) = (time / 3600, time / 60 % 60);
    Some(Scale::Tt.to_epoch(&DateTime { date: day, hour, minute, second: TimeOffset::ZERO }))
}

impl GravityFile {
    /// Reads coefficients up to `degree` and `order`, or as many as the file has.
    pub fn parse(text: &[u8], degree: usize, order: usize) -> Result<Self, Error> { Self::parse_as(GravityFormat::Icgem, text, degree, order) }

    /// Reads a file in ICGEM format with its coefficients as they are.
    fn icgem(text: &str, degree: usize, order: usize, missing: bool, how: &mut Reading) -> Result<Self, Error> {
        let mut file = Self { mu: f64::NAN, radius: f64::NAN, degree, order, constant: Vec::new(), varying: Varying::default(), drifts: Vec::new(), normalized: true, tides: TideSystem::Unknown };
        let wanted = (degree, order);
        let (mut version, mut sigmas, mut in_header, mut empty) = (1.0, None, true, true);
        let mut rates: Vec<f64> = Vec::new();
        for (i, line) in Lines(text).enumerate() {
            let line = line.trim_matches(|c| c <= ' ');
            let tab = words(line);
            let Some(&key) = tab.first() else { continue };
            let ok = if in_header { file.header(&tab, &mut version, &mut sigmas, &mut in_header, wanted, &|degree, order| has_room(degree, order, text.len(), missing), how) } else {
                match key {
                    "gfc" | "gfct" | "dot" | "trnd" | "asin" | "acos" => { empty = false; file.coefficient(&tab, version, sigmas.unwrap_or(0), &mut rates, how) }
                    _ => Some(()),
                }
            };
            ok.ok_or_else(|| how.error(i + 1, line))?;
        }
        if in_header || empty || sigmas.is_none() || file.constant.is_empty() || file.mu.is_nan() || file.radius.is_nan() {
            return Err(incomplete("ICGEMFormatReader"));
        }
        complete(&mut file.constant, file.degree, file.order, missing)?;
        file.varying = file.varying.finish();
        Ok(file)
    }

    #[allow(clippy::too_many_arguments)]
    fn header(&mut self, tab: &[&str], version: &mut f64, sigmas: &mut Option<usize>, in_header: &mut bool, wanted: (usize, usize), fits: &dyn Fn(usize, usize) -> bool, how: &mut Reading) -> Option<()> {
        if tab[0] == "end_of_head" { *in_header = false; }
        let Some(&value) = tab.get(1) else { return Some(()) };
        match tab[0] {
            "format" => {
                let digits = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit());
                *version = value.strip_prefix("icgem").filter(|v| v.split_once('.').is_some_and(|(a, b)| digits(a) && digits(b)))?.parse().ok()?;
                if *version > 2.0 { return None; }
            }
            "product_type" if value != "gravity_field" => return None,
            "tide_system" => self.tides = match value { "zero_tide" => TideSystem::ZeroTide, "tide_free" => TideSystem::TideFree, "unknown" => TideSystem::Unknown, _ => return None },
            "norm" => self.normalized = match value { "fully_normalized" => true, "unnormalized" => false, _ => return None },
            "radius" => self.radius = number(value)?,
            "max_degree" => {
                let degree = value.parse::<i32>().ok()?;
                if degree < 0 { return how.fail(no_term(degree, 0, degree, degree)); }
                self.degree = wanted.0.min(degree as usize);
                self.order = wanted.1.min(self.degree);
                if !fits(self.degree, self.order) { return how.fail(Error::refused(format!("a file with {value} for its degree, for which it is too short"))); }
                self.constant = vec![[f64::NAN; 2]; index(self.degree + 1, 0)];
            }
            "errors" => *sigmas = Some(match value.to_uppercase().as_str() {
                "NO" => 0, "CALIBRATED" | "FORMAL" => 2, "CALIBRATED_AND_FORMAL" => 4, _ => return None,
            }),
            k if k.ends_with("gravity_constant") => self.mu = number(value)?,
            _ => {}
        }
        Some(())
    }

    fn coefficient(&mut self, tab: &[&str], version: f64, sigmas: usize, rates: &mut Vec<f64>, how: &mut Reading) -> Option<()> {
        let found = (tab.get(1)?.parse().ok()?, tab.get(2)?.parse().ok()?);
        if self.constant.is_empty() { return how.break_off(Error::unchecked("a coefficient before the degree of the file")); }
        let Some((n, m)) = wanted(found.0, found.1, self.degree, self.order) else { return Some(()) };
        let (i, size) = (index(n, m), self.constant.len());
        let cs = || Some([number(tab[3])?, number(tab[4])?]);
        if tab[0] == "gfc" {
            if tab.len() < 5 { return None; }
            for k in 0..2 { put(&mut self.constant[i][k], number(tab[3 + k])?, (n, m), how)?; }
            return Some(());
        }
        // these have dates, each for itself
        let (spans, wave) = (version >= 2.0, tab[0] == "asin" || tab[0] == "acos");
        if tab.len() < 5 + if tab[0] != "gfct" && !wave && !spans { 0 } else { sigmas + 1 + if spans { 1 + wave as usize } else { 0 } } || spans && tab[0] == "dot" { return None; }
        let extra = &tab[(5 + sigmas).min(tab.len())..];
        let varying = &mut self.varying;
        if tab[0] == "gfct" {
            if varying.spans.is_none() { varying.spans = Some(Spans::new((!spans).then(|| varying.copy(None, size)))); }
            self.constant[i] = [0.0; 2];
        }
        let span = if spans { Some((date(extra[0], how)?, date(extra[1], how)?)) } else { None };
        // one date holds for a whole file without spans
        let reference = match span { Some(span) => Some(span.0), None if tab[0] == "gfct" => Some(date(extra[0], how)?), None => None };
        if !spans && let (Some(known), Some(date)) = (varying.parts.first().map(|p| p.reference), reference) && known != date { return how.fail(other_date(known, date)); }
        let mut rate = 0.0;
        if wave {
            rate = TWO_PI / (number(extra[if spans { 2 } else { 0 }])? * JULIAN_YEAR);
            // periods that agree to the last bit but one count as the same
            rate = rates.iter().copied().find(|r| r.to_bits().abs_diff(rate.to_bits()) <= 1).unwrap_or_else(|| { rates.push(rate); rate });
        }
        // without spans there is one container for all dates
        let active = match (span, &varying.spans) { (_, None) => None, (Some((from, to)), _) => varying.active(from, to, size), (None, Some(spans)) => Some(vec![spans.list[0].1]) };
        // a part that several spans have gets a term once for each
        for container in active.unwrap_or_else(|| vec![None]) {
            let Some(container) = container else { return how.break_off(Error::unchecked("a term for a time without any coefficients")) };
            let place = &mut varying.containers[container][i];
            if tab[0] == "gfct" {
                if place.is_some() { return how.fail(Error::new(Orekit::DuplicatedGravityFieldCoefficientInFile, ["C/S".into(), n.into(), m.into(), Of::File])); }
                *place = Some(varying.parts.len());
                varying.parts.push(Part::new(cs()?, reference?));
                continue;
            }
            let part = &mut varying.parts[(*place)?];
            let wave = Wave { cs: cs()?, reference: span.map_or(part.reference, |s| s.0), rate };
            match tab[0] {
                "acos" => part.cos.push(wave),
                "asin" => part.sin.push(wave),
                _ => part.trend = wave.cs.map(|x| x / JULIAN_YEAR),
            }
        }
        Some(())
    }

    /// (C, S) by degree and order as they are at `date`, or an error if the file does not cover it. As in Orekit, a coefficient without a value then is zero
    /// if others have one.
    pub fn at(&self, date: Epoch) -> Result<impl Fn(usize, usize) -> [f64; 2] + use<>, Error> {
        let mut now = self.constant.clone();
        self.varying_at(date, |_, _| true, |n, m, cs| now[index(n, m)] = cs)?;
        Ok(move |n, m| now[index(n, m)])
    }

    /// Gives degree, order and value (C, S) of all wanted coefficients as they are at `date`, if any of the file change with time.
    pub(crate) fn varying_at(&self, date: Epoch, wanted: impl Fn(usize, usize) -> bool, mut put: impl FnMut(usize, usize, [f64; 2])) -> Result<(), Error> {
        let Varying { spans, containers, parts } = &self.varying;
        let Some(spans) = spans else { return Ok(()) };
        let container = &containers[spans.list[spans.find(date)].1.ok_or_else(|| Error::unchecked("a date for which the gravity field file has nothing"))?];
        // the terms share a few dates and rates
        let mut times: Vec<(Epoch, f64)> = Vec::new();
        let mut waves: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for (n, m) in (0..=self.degree).flat_map(|n| (0..=n).map(move |m| (n, m))).filter(|&(n, m)| wanted(n, m)) {
            let mut cs = [0.0; 2];
            if let Some(part) = container[index(n, m)].map(|p| &parts[p]) {
                let mut since = |reference: Epoch| times.iter().find(|x| x.0 == reference).map(|x| x.1).unwrap_or_else(|| { let s = date.since(reference); times.push((reference, s)); s });
                let time = since(part.reference);
                cs = std::array::from_fn(|k| part.base[k] + time * part.trend[k]);
                for (terms, pick) in [(&part.cos, 1), (&part.sin, 0)] {
                    for t in terms {
                        let of = [since(t.reference), t.rate];
                        let wave = waves.iter().find(|w| w.0 == of).map(|w| w.1).unwrap_or_else(|| { let w = sin_cos(of[0] * of[1]).into(); waves.push((of, w)); w })[pick];
                        for k in 0..2 { cs[k] += t.cs[k] * wave; }
                    }
                }
            }
            // one without a value at this date has its constant part, which is mostly zero; the sum with a zero would lose the sign of another one
            let constant = self.constant[index(n, m)];
            put(n, m, if self.drifts.is_empty() { std::array::from_fn(|k| constant[k] + cs[k]) } else if container[index(n, m)].is_some() { cs } else { constant });
        }
        Ok(())
    }

    /// The part of a coefficient (C, S) that does not change, which is nothing if the other part is not.
    pub(crate) fn constant(&self, n: usize, m: usize) -> [f64; 2] { self.constant[index(n, m)] }

    /// Whether there are coefficients that change with time.
    pub fn is_varying(&self) -> bool { self.varying.spans.is_some() }

    /// The field without normalization, as `GravityFields.getUnnormalizedProvider` gives it for this file. An error if the degree is too high, or if the file has none: then the
    /// coefficients have changed already, and [`Self::read_plain`] gives those of the file.
    pub fn plain(self) -> Result<Self, Error> {
        if !self.normalized { return Err(Error::refused("coefficients that are not normalized in the file")); }
        self.scaled(|x, f| x * f)
    }

    /// The field with coefficients that a function made of one and of a factor multiplies.
    fn scaled(mut self, scale: impl Fn(f64, f64) -> f64) -> Result<Self, Error> {
        let factors = super::normalization::factors(self.degree, self.order)?;
        let factor = |i: usize| { let (n, m) = place(i); factors[n].get(m).copied().unwrap_or(1.0) };
        let of = |i: usize| scale(1.0, factor(i));
        for (i, cs) in self.constant.iter_mut().enumerate() { let f = of(i); *cs = cs.map(|x| x * f); }
        let Varying { containers, parts, .. } = &mut self.varying;
        // each part belongs to one coefficient, though several containers may have it
        let mut owners = vec![0; parts.len()];
        for container in containers { for (i, part) in container.iter().enumerate() { if let Some(p) = part { owners[*p] = i; } } }
        for (part, i) in parts.iter_mut().zip(owners) {
            let f = of(i);
            let waves = part.cos.iter_mut().chain(&mut part.sin).map(|w| &mut w.cs);
            for cs in [&mut part.base, &mut part.trend].into_iter().chain(waves) { *cs = cs.map(|x| f * x); }
            // Orekit puts the year and the factor together first
            if let Some(drift) = self.drifts.get(i) { let f = scale(1.0 / JULIAN_YEAR, factor(i)); part.trend = drift.map(|d| d * f); }
        }
        Ok(self)
    }

    /// The field as it is at `date`.
    pub fn gravity(&self, date: Epoch) -> Result<Gravity, Error> {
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
        let start = date("20000101.0000", &mut Reading::strict()).unwrap();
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
        // a value for all of a gap between others, which Orekit reads only if it comes first
        let (parts, whole) = ("gfct 2 0 1 0 20000101.0000 20010101.0000\ngfct 2 0 1 0 20020101.0000 20030101.0000\n", "gfct 1 0 1 0 20000101.0000 20030101.0000\n");
        assert!(GravityFile::parse(format!("{HEAD}{whole}{parts}").as_bytes(), 9, 9).is_ok() && GravityFile::parse(format!("{HEAD}{parts}{whole}").as_bytes(), 9, 9).is_err());
        // dates in the wrong order are read, but there is no value then
        let dated = |from: &str, to: &str| GravityFile::parse(format!("{HEAD}gfct 2 0 -4.8e-4 0 {from} {to}\n").as_bytes(), 9, 9).unwrap().at(date("20020101.0000", &mut Reading::strict()).unwrap()).is_ok();
        assert!(dated("20000101.0000", "20050101.0000") && !dated("20050101.0000", "20000101.0000") && !dated("20000101.0000", "20000101.0000"));
    }

    #[test]
    fn a_later_line_can_change_the_values_of_another_coefficient() {
        let c20 = |lines: &str| GravityFile::parse(format!("{HEAD}{lines}").as_bytes(), 9, 9).unwrap().at(date("20080101.0000", &mut Reading::strict()).unwrap()).map(|f| f(2, 0)[0]);
        let (first, second, other) = ("gfct 2 0 1 0 19810101.0000 20030101.0000\n", "gfct 2 0 2 0 20030101.0000 20130101.0000\n", "gfct 1 0 3 0 19900101.0000 20030101.0000\n");
        assert_eq!([c20(&format!("{first}{second}{other}")), c20(&format!("{other}{first}{second}")), c20(&format!("{first}{other}"))], [Ok(1.0), Ok(2.0), Ok(1.0)]);
    }
}
