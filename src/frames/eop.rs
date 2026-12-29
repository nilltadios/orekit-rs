//! Earth orientation parameters read from IERS files.
mod field;
use super::conventions::Conventions;
use super::dual::Dual;
use super::poisson::Arguments;
use super::realizations::{ItrfVersion, ItrfVersions};
use crate::math::fast::TWO_PI;
use crate::gnss::Lines;
use crate::lof::Number;
use crate::math::hermite::Hermite;
use crate::math::second::Second;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::ops::Range;

const ARC_SECOND: f64 = TWO_PI / 1296000.0;

/// Values at 0h UTC of one day; angles in radians, times in seconds.
#[derive(Clone, Copy, Debug)]
pub struct EopEntry {
    pub date: Epoch,
    pub ut1_utc: f64, pub lod: f64,
    pub x: f64, pub y: f64, pub x_rate: f64, pub y_rate: f64,
    /// Celestial pole offsets for the CIO-based transformation.
    pub dx: f64, pub dy: f64,
    /// The same for the equinox-based transformation: corrections of the nutation in longitude and obliquity.
    pub dd_psi: f64, pub dd_epsilon: f64,
    pub itrf: ItrfVersion,
    pub kind: EopKind,
}

/// How sure the values of a day are, as far as a file says so (`EopDataType`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum EopKind { #[default] Unknown, Final, Rapid, Predicted }

/// Earth orientation history with cubic interpolation, optionally corrected for ocean tides.
#[derive(Clone, Debug)]
pub struct Eop {
    entries: Vec<EopEntry>,
    pub conventions: Conventions,
    pub tides: bool,
    /// False for Orekit's frames "without EOP corrections", which differ from those with an empty history in 1996.
    pub corrected: bool,
}

/// Everything the Earth-fixed transform needs at one date.
#[derive(Clone, Copy, Debug, Default)]
pub struct EopValues { pub ut1_utc: f64, pub lod: f64, pub x: f64, pub y: f64, pub dx: f64, pub dy: f64 }

/// The days of a file for [`Eop::parse_finals`].
pub(super) fn finals(text: &str, utc: &Utc, conventions: Conventions, name: &str, versions: &ItrfVersions, how: &mut Reading) -> Result<Vec<EopEntry>, String> {
    let mut itrf = versions.of_file(name);
    let mas = 1.0e-3 * ARC_SECOND;
    let mut entries: Vec<EopEntry> = Vec::new();
    for (n, line) in (1..).zip(Lines(text)) {
        let line = if line.is_ascii() { std::borrow::Cow::from(line) } else {
            // they may be after the columns; what takes their place is neither blank nor part of a number
            how.must(n, "characters that are not ASCII")?;
            line.chars().flat_map(|c| std::iter::repeat_n(if c.is_ascii() { c } else { '\x7f' }, c.len_utf16())).collect()
        };
        let mut columns = Columns { line: &line, n, how };
        let date = columns.date()?;
        let time = DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO };
        let epoch = Scale::Utc(utc).to_epoch(&time);
        // fields of Bulletin B, else of Bulletin A, else zero; those of Bulletin A have uncertainties
        let [x, y] = match columns.numbers(134, 154, Kind::Values)? { Some(v) => v, None => columns.numbers(16, 55, Kind::Sourced)?.map_or([0.0; 2], |[x, _, y, _]| [x, y]) };
        let [ut1_utc] = match columns.numbers(154, 165, Kind::Values)? { Some(v) => v, None => columns.numbers(57, 78, Kind::Sourced)?.map_or([0.0], |[v, _]| [v]) };
        let lod = columns.numbers(79, 93, Kind::Uncertain)?.map_or(f64::NAN, |[v, _]| 1.0e-3 * v);
        // the two files differ in the meaning of these columns only
        let offsets = match columns.numbers(165, 185, Kind::Values)? { Some(v) => Some(v), None => columns.numbers(95, 134, Kind::Sourced)?.map(|[a, _, b, _]| [a, b]) }.map(|v| v.map(|v| mas * v));
        let ([dx, dy], [dd_psi, dd_epsilon]) = match offsets {
            None => ([0.0; 2], [0.0; 2]),
            Some(offsets) if conventions == Conventions::Iers1996 => (conventions.to_pole_offsets(epoch, offsets), offsets),
            Some(offsets) => (offsets, conventions.to_nutation_offsets(epoch, offsets)),
        };
        let kind = [(134..154, 16..55), (154..165, 57..78), (165..185, 95..134)].into_iter().map(|(last, first)| columns.kind(last, first)).find(|k| *k != EopKind::Unknown).unwrap_or_default();
        entries.push(EopEntry { date: epoch, itrf: itrf(date.mjd()), dx, dy, dd_psi, dd_epsilon, x: ARC_SECOND * x, y: ARC_SECOND * y, ut1_utc, lod, x_rate: f64::NAN, y_rate: f64::NAN, kind });
    }
    Ok(entries)
}

/// What is in columns: values, values that are each followed by their uncertainty, or these after a letter for their source.
#[derive(Clone, Copy, PartialEq)]
enum Kind { Values, Uncertain, Sourced }

/// A line of `finals2000A`.
struct Columns<'a, 'h> { line: &'a str, n: usize, how: &'h mut Reading }

impl<'a> Columns<'a, '_> {
    fn part(&self, start: usize, end: usize) -> &'a str { self.line.get(start..end).unwrap_or("") }

    /// Of the values of Bulletin B in some columns, or else of those of Bulletin A, which begin with a letter.
    fn kind(&self, last: Range<usize>, first: Range<usize>) -> EopKind {
        if self.part(last.start, last.end).bytes().any(|b| b > b' ') { return EopKind::Final; }
        match self.part(first.start, first.end).trim_start_matches([' ', '\t']).bytes().next() { Some(b'P') => EopKind::Predicted, Some(b'I') => EopKind::Rapid, _ => EopKind::Unknown }
    }

    fn date(&mut self) -> Result<Date, String> {
        let part = self.part(0, 15);
        let read = || {
            let two = |i: usize| part.get(i..i + 2).filter(|p| !p.starts_with(['+', '-']) && p.ends_with(|c: char| c.is_ascii_digit()))?.trim_start_matches([' ', '\t']).parse::<i32>().ok();
            let (day, zeros) = part.get(6..)?.strip_prefix([' ', '\t'])?.trim_start_matches([' ', '\t']).split_once('.')?;
            if zeros.is_empty() || zeros.bytes().any(|c| c != b'0') || !day.bytes().all(|c| c.is_ascii_digit()) { return None; }
            Some(([two(0)?, two(2)?, two(4)?], Date::from_mjd(day.parse().ok()?)))
        };
        let (written, date) = read().ok_or_else(|| format!("finals2000A line {}: there is no date", self.n))?;
        if written != [date.year % 100, date.month, date.day] { return Err(format!("finals2000A line {}: the date does not fit the day", self.n)); }
        Ok(date)
    }

    /// The numbers that fill a part of the line; nothing if it is blank. Uncertainties need not be numbers, only look like them: a point alone is one.
    fn numbers<const N: usize>(&mut self, start: usize, end: usize, kind: Kind) -> Result<Option<[f64; N]>, String> {
        let part = self.part(start, end);
        if part.bytes().all(|b| b <= b' ') { return Ok(None); }
        let blank = [' ', '\t'];
        let mut rest = Some(part);
        if kind == Kind::Sourced { rest = part.trim_start_matches(blank).strip_prefix(['I', 'P']); }
        let mut out = [""; N];
        for v in &mut out {
            // digits may be missing on both sides of the point
            let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
            let next = rest.map(|r| r.trim_start_matches(blank));
            let split = next.and_then(|next| {
                let point = next.starts_with('-') as usize;
                let point = point + digits(&next[point..]);
                next[point..].starts_with('.').then(|| next.split_at(point + 1 + digits(&next[point + 1..])))
            });
            let Some((number, after)) = split else { return Err(format!("finals2000A line {}: bad number {:?}", self.n, next.unwrap_or(part))) };
            *v = number;
            rest = Some(after);
        }
        if rest != Some("") { return Err(format!("finals2000A line {}: bad number {:?}", self.n, rest.unwrap_or(""))); }
        // Java looks at the numbers only when all of them are in their places
        let mut numbers = [0.0; N];
        for (i, (v, number)) in numbers.iter_mut().zip(out).enumerate() {
            *v = match number.parse() {
                Ok(v) => v,
                Err(_) if kind != Kind::Values && i % 2 == 1 => f64::NAN,
                Err(_) => return Err(self.how.end(self.n, format!("bad number {number:?}"))),
            };
        }
        Ok(Some(numbers))
    }
}

impl Eop {
    pub const EMPTY: Self = Self { entries: Vec::new(), conventions: Conventions::Iers2010, tides: false, corrected: true };

    /// No Earth orientation corrections at all: UT1 is UTC and the pole does not move.
    pub const fn uncorrected(conventions: Conventions) -> Self { Self { entries: Vec::new(), conventions, tides: false, corrected: false } }

    /// Reads `finals2000A` for the 2010 conventions.
    pub fn parse_finals2000a(text: &str, utc: &Utc, tides: bool) -> Result<Self, String> {
        Self::parse_finals(text, utc, Conventions::Iers2010, tides, "finals2000A.all", &ItrfVersions::default())
    }

    /// Reads the fixed-column IERS format: `finals.all` for the 1996 conventions, `finals2000A.all` for the others.
    /// Bulletin B values win over Bulletin A. Like Orekit, blank fields after the end of the predictions are read as zero.
    pub fn parse_finals(text: &str, utc: &Utc, conventions: Conventions, tides: bool, name: &str, versions: &ItrfVersions) -> Result<Self, String> {
        Self::new(finals(text, utc, conventions, name, versions, &mut Reading::strict())?, conventions, tides)
    }

    /// From one entry per day in order of time. A missing (NaN) length of day or pole rate comes from the days around.
    pub fn new(entries: Vec<EopEntry>, conventions: Conventions, tides: bool) -> Result<Self, String> {
        if entries.windows(2).any(|w| w[0].date >= w[1].date) { return Err("Earth orientation: dates are not increasing".into()); }
        if !entries.is_empty() && entries.len() < 4 { return Err("Earth orientation: fewer than four days".into()); }
        let mut eop = Self { entries, conventions, tides, corrected: true };
        let rates: Vec<[f64; 3]> = eop.entries.iter().map(|e| {
            let mut h = Hermite::<4, 3>::new();
            for f in eop.neighbors::<4>(e.date) { h.add(f.date.since(e.date), &[[f.ut1_utc, f.x, f.y]]); }
            h.at_zero::<2>()[1]
        }).collect();
        for (e, [ut1, x, y]) in eop.entries.iter_mut().zip(rates) {
            if e.lod.is_nan() { e.lod = -JULIAN_DAY * ut1; }
            if e.x_rate.is_nan() { e.x_rate = x; }
            if e.y_rate.is_nan() { e.y_rate = y; }
        }
        Ok(eop)
    }

    pub fn entries(&self) -> &[EopEntry] { &self.entries }

    fn covers(&self, date: Epoch) -> bool {
        matches!((self.entries.first(), self.entries.last()), (Some(a), Some(b)) if a.date <= date && date <= b.date)
    }

    #[inline(always)]
    fn neighbors<const N: usize>(&self, date: Epoch) -> &[EopEntry; N] {
        let e = &self.entries;
        // days are one second longer at leap seconds only, so this guess is right or one too far
        let mut i = ((date.0.seconds - e[0].date.0.seconds) / 86400).clamp(0, e.len() as i64 - 1) as usize;
        while i > 0 && e[i].date > date { i -= 1; }
        while i + 1 < e.len() && e[i + 1].date <= date { i += 1; }
        let end = e.len().min(i.saturating_sub((N - 1) / 2) + N);
        e[end - N..end].try_into().unwrap()
    }

    /// Realization of the ITRF the data refer to.
    pub fn itrf_version(&self, date: Epoch) -> ItrfVersion {
        if self.covers(date) { self.neighbors::<1>(date)[0].itrf } else { ItrfVersion::I2014 }
    }

    /// How sure the last values before a date are.
    pub fn kind(&self, date: Epoch) -> EopKind { if self.covers(date) { self.neighbors::<1>(date)[0].kind } else { EopKind::Unknown } }

    /// Corrections of the nutation in longitude and in obliquity.
    pub(super) fn nutation_offsets(&self, date: Epoch) -> [Dual; 2] {
        let [v, d] = self.around_nutation(date).map_or([[0.0; 2]; 2], |h| h.dual_at_zero());
        std::array::from_fn(|k| Dual { v: v[k], d: d[k] })
    }

    /// The same with their second derivatives.
    pub(super) fn nutation_offsets_twice(&self, date: Epoch) -> [Second; 2] { self.around_nutation(date).map_or([Second::ZERO; 2], |h| h.value_at(Second::variable(0.0))) }

    fn around_nutation(&self, date: Epoch) -> Option<Hermite<4, 2>> {
        self.covers(date).then(|| {
            let mut h = Hermite::new();
            for e in self.neighbors::<4>(date) { h.add(e.date.since(date), &[[e.dd_psi, e.dd_epsilon]]); }
            h
        })
    }

    /// Celestial pole offsets and pole coordinates with their rates. Here Orekit interpolates the coordinates of the pole
    /// without the rates of the table, unlike in [`Eop::at`].
    pub(super) fn varying(&self, date: Epoch) -> [Dual; 4] {
        let mut out = [Dual::constant(0.0); 4];
        if self.covers(date) {
            let mut h = Hermite::<4, 4>::new();
            for e in self.neighbors::<4>(date) { h.add(e.date.since(date), &[[e.dx, e.dy, e.x, e.y]]); }
            let [v, d] = h.dual_at_zero();
            out = std::array::from_fn(|k| Dual { v: v[k], d: d[k] });
        }
        if self.tides {
            let series = self.conventions.ocean_tides();
            let a = Arguments::tidal(self.conventions, date);
            let v = series.value(&a);
            for k in 0..2 { out[k + 2] = out[k + 2] + Dual { v: v[k], d: series.constant_rate(k, &a) }; }
        }
        out
    }

    /// UT1-UTC, length-of-day excess, pole coordinates and celestial pole offsets.
    pub fn at(&self, date: Epoch) -> EopValues {
        let mut v = EopValues::default();
        if self.covers(date) {
            let near = self.neighbors::<4>(date);
            let first = near[0].ut1_utc;
            let mut before_leap = true;
            let mut h = Hermite::<4, 4>::new();
            for e in near {
                let mut dut = e.ut1_utc;
                // remove the one-second step at a leap second, and put it back once past it
                if e.ut1_utc - first > 0.9 {
                    dut -= 1.0;
                    if e.date.shifted(-1.0) <= date { before_leap = false; }
                }
                h.add(e.date.since(date), &[[dut, e.lod, e.dx, e.dy]]);
            }
            let [dut, lod, dx, dy] = h.at_zero::<1>()[0];
            let mut h = Hermite::<4, 2>::new();
            for e in self.neighbors::<2>(date) { h.add(e.date.since(date), &[[e.x, e.y], [e.x_rate, e.y_rate]]); }
            let [x, y] = h.at_zero::<1>()[0];
            v = EopValues { ut1_utc: if before_leap { dut } else { dut + 1.0 }, lod, x, y, dx, dy };
        }
        if self.tides {
            let series = self.conventions.ocean_tides();
            let a = Arguments::tidal(self.conventions, date);
            let [x, y, ut1] = series.value(&a);
            v.x += x;
            v.y += y;
            v.ut1_utc += ut1;
            v.lod += series.constant_rate(2, &a) * -JULIAN_DAY;
        }
        v
    }
}
