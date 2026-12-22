//! Earth orientation parameters read from IERS `finals2000A` files.
use super::poisson::Arguments;
use super::series::TIDES;
use crate::math::fast::TWO_PI;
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
}

/// Earth orientation history with cubic interpolation, optionally corrected for ocean tides.
#[derive(Clone, Debug)]
pub struct Eop { entries: Vec<EopEntry>, pub tides: bool }

/// Everything the Earth-fixed transform needs at one date.
#[derive(Clone, Copy, Debug, Default)]
pub struct EopValues { pub ut1_utc: f64, pub lod: f64, pub x: f64, pub y: f64, pub dx: f64, pub dy: f64 }

/// Newton's divided differences at zero for `N` samples of `K` values, one derivative at most per sample.
struct Hermite<const N: usize, const K: usize> { x: [f64; N], bottom: [[f64; K]; N], top: [[f64; K]; N], n: usize }

impl<const N: usize, const K: usize> Hermite<N, K> {
    #[inline(always)]
    fn new() -> Self { Self { x: [0.0; N], bottom: [[0.0; K]; N], top: [[0.0; K]; N], n: 0 } }

    /// `rows` holds the value at `x`, then its derivative.
    #[inline(always)]
    fn add(&mut self, x: f64, rows: &[[f64; K]]) {
        for (i, &row) in rows.iter().enumerate() {
            let n = self.n;
            self.bottom.copy_within(n - i..n, n - i + 1);
            self.bottom[n - i] = row;
            let mut b0 = row;
            for p in (0..n - i).rev() {
                let inv = 1.0 / (x - self.x[p]);
                b0 = std::array::from_fn(|k| inv * (b0[k] - self.bottom[p][k]));
                self.bottom[p] = b0;
            }
            self.top[n] = b0;
            self.x[n] = x;
            self.n += 1;
        }
    }

    #[inline(always)]
    fn at_zero(&self) -> [f64; K] {
        let mut v = [0.0; K];
        let mut c = 1.0;
        for i in 0..self.n {
            for k in 0..K { v[k] += self.top[i][k] * c; }
            c *= 0.0 - self.x[i];
        }
        v
    }

    fn rate_at_zero(&self) -> [f64; K] {
        let mut v = [0.0; K];
        let (mut c0, mut c1) = (1.0, 0.0);
        for i in 0..self.n {
            let dx = 0.0 - self.x[i];
            for k in 0..K { v[k] += self.top[i][k] * c1; }
            c1 *= dx;
            c1 += 1.0 * c0;
            c0 *= dx;
        }
        v
    }
}

impl Eop {
    pub const EMPTY: Self = Self { entries: Vec::new(), tides: false };

    /// Reads the fixed-column IERS format. Bulletin B values win over Bulletin A.
    /// Like Orekit, blank fields after the end of the predictions are read as zero.
    pub fn parse_finals2000a(text: &str, utc: &Utc, tides: bool) -> Result<Self, String> {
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
            let time = DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO };
            let lod = part(79, 86);
            entries.push(EopEntry {
                date: Scale::Utc(utc).to_epoch(&time),
                x: pick((134, 144), (17, 27), ARC_SECOND)?,
                y: pick((144, 154), (36, 46), ARC_SECOND)?,
                ut1_utc: pick((154, 165), (58, 68), 1.0)?,
                lod: if lod.is_empty() { f64::NAN } else { 1.0e-3 * num(lod)? },
                dx: pick((165, 175), (97, 106), mas)?,
                dy: pick((175, 185), (116, 125), mas)?,
                x_rate: f64::NAN, y_rate: f64::NAN,
            });
        }
        if entries.windows(2).any(|w| w[0].date >= w[1].date) { return Err("finals2000A: dates are not increasing".into()); }
        if !entries.is_empty() && entries.len() < 4 { return Err("finals2000A: fewer than four days".into()); }
        let mut eop = Self { entries, tides };
        let rates: Vec<[f64; 3]> = eop.entries.iter().map(|e| {
            let mut h = Hermite::<4, 3>::new();
            for f in eop.neighbors::<4>(e.date) { h.add(f.date.since(e.date), &[[f.ut1_utc, f.x, f.y]]); }
            h.rate_at_zero()
        }).collect();
        for (e, [ut1, x, y]) in eop.entries.iter_mut().zip(rates) {
            if e.lod.is_nan() { e.lod = -JULIAN_DAY * ut1; }
            e.x_rate = x;
            e.y_rate = y;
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
            let [dut, lod, dx, dy] = h.at_zero();
            let mut h = Hermite::<4, 2>::new();
            for e in self.neighbors::<2>(date) { h.add(e.date.since(date), &[[e.x, e.y], [e.x_rate, e.y_rate]]); }
            let [x, y] = h.at_zero();
            v = EopValues { ut1_utc: if before_leap { dut } else { dut + 1.0 }, lod, x, y, dx, dy };
        }
        if self.tides {
            let a = Arguments::new(date).with_tides(date);
            let [x, y, ut1] = TIDES.value(&a);
            v.x += x;
            v.y += y;
            v.ut1_utc += ut1;
            v.lod += TIDES.constant_rate(2, &a) * -JULIAN_DAY;
        }
        v
    }
}
