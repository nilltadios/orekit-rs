//! Earth orientation parameters read from IERS files.
mod field;
use super::conventions::Conventions;
use super::dual::Dual;
use super::poisson::Arguments;
use super::realizations::{ItrfVersion, ItrfVersions};
use crate::math::fast::TWO_PI;
use crate::lof::Number;
use crate::math::hermite::Hermite;
use crate::math::second::Second;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};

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
}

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
pub(super) fn finals(text: &str, utc: &Utc, conventions: Conventions, name: &str, versions: &ItrfVersions) -> Result<Vec<EopEntry>, String> {
    let mut itrf = versions.of_file(name);
    let mas = 1.0e-3 * ARC_SECOND;
    let mut entries: Vec<EopEntry> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let part = |a: usize, b: usize| if line.len() >= b { line[a..b].trim() } else { "" };
        let num = |s: &str| s.parse::<f64>().map_err(|_| format!("finals2000A line {}: bad number {s:?}", n + 1));
        // Bulletin B fields, else Bulletin A fields, else zero
        let pick = |b: (usize, usize), a: (usize, usize), scale: f64| -> Result<f64, String> {
            let (b, a) = (part(b.0, b.1), part(a.0, a.1));
            if !b.is_empty() { Ok(scale * num(b)?) } else if !a.is_empty() { Ok(scale * num(a)?) } else { Ok(0.0) }
        };
        if !line.is_ascii() || line.len() < 15 { return Err(format!("finals2000A line {}: too short", n + 1)); }
        let date = Date::from_mjd(num(part(7, 15))? as i32);
        if [part(0, 2), part(2, 4), part(4, 6)].map(|s| s.parse().ok()) != [date.year % 100, date.month, date.day].map(Some) { return Err(format!("finals2000A line {}: the date does not fit the day", n + 1)); }
        let time = DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO };
        let lod = part(79, 86);
        let epoch = Scale::Utc(utc).to_epoch(&time);
        // the two files differ in the meaning of these columns only
        let offsets = [pick((165, 175), (97, 106), mas)?, pick((175, 185), (116, 125), mas)?];
        let blank = part(165, 185).is_empty() && part(95, 134).is_empty();
        let ([dx, dy], [dd_psi, dd_epsilon]) = if blank { (offsets, offsets) }
            else if conventions == Conventions::Iers1996 { (conventions.to_pole_offsets(epoch, offsets), offsets) }
            else { (offsets, conventions.to_nutation_offsets(epoch, offsets)) };
        entries.push(EopEntry {
            date: epoch, itrf: itrf(date.mjd()), dx, dy, dd_psi, dd_epsilon,
            x: pick((134, 144), (17, 27), ARC_SECOND)?,
            y: pick((144, 154), (36, 46), ARC_SECOND)?,
            ut1_utc: pick((154, 165), (58, 68), 1.0)?,
            lod: if lod.is_empty() { f64::NAN } else { 1.0e-3 * num(lod)? },
            x_rate: f64::NAN, y_rate: f64::NAN,
        });
    }
    Ok(entries)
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
        Self::new(finals(text, utc, conventions, name, versions)?, conventions, tides)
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
