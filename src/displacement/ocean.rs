//! Ocean loading: 11 tides given for each site in a BLQ file, from which the effects of 342 are interpolated.
use super::tables::{AMPLITUDES, MAIN, MULTIPLIERS};
use crate::ellipsoid::Geodetic;
use crate::errors::{Error, Orekit, Part};
use crate::frames::{Earth, EarthShift};
use crate::gnss::Lines;
use crate::math::fast::{hypot, sin_cos, to_radians};
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::reading::Reading;
use crate::time::Epoch;
use std::collections::BTreeSet;
use std::f64::consts::PI;

const W: usize = 8;
const GROUPS: usize = MULTIPLIERS.len();
/// Splines have one piece less than the main tides of their species, and start here among all pieces.
const FIRST: [usize; 3] = [0, 2, 5];
/// Columns of a BLQ file: species, and position in it.
const COLUMNS: [(usize, usize); 11] = [(2, 1), (2, 2), (2, 0), (2, 3), (1, 3), (1, 1), (1, 2), (1, 0), (0, 2), (0, 1), (0, 0)];

/// What the ocean does to one site.
#[derive(Clone, Debug)]
pub struct Loading {
    pub name: String,
    /// Site as given in the file, latitude and longitude in rad.
    pub site: Geodetic,
    /// Per species and main tide: real and imaginary parts of the scaled displacements up, to the west and to the south.
    admittance: [[[f64; 6]; 4]; 3],
}

/// Phase of every tide at one date, and where its rate is among those of the main tides.
#[derive(Clone, Debug)]
pub struct OceanMoment {
    phase: [Lanes<W>; GROUPS],
    piece: [[u8; W]; GROUPS],
    /// Rate after that of the start of the piece.
    after: [Lanes<W>; GROUPS],
    rates: [[f64; 4]; 3],
}

impl OceanMoment {
    pub fn at(earth: &Earth, shift: Option<&EarthShift>, date: Epoch) -> Self {
        let a = super::arguments(earth, shift, date);
        let sum = |g: usize, a: &[f64; 15]| {
            let m = &MULTIPLIERS[g];
            (1..6).fold(Lanes(m[0].map(f64::from)) * a[0], |s, k| s + Lanes(m[k].map(f64::from)) * a[k])
        };
        let rate: [Lanes<W>; GROUPS] = std::array::from_fn(|g| sum(g, &a.rate));
        let mut rates = [[f64::NAN; 4]; 3];
        for (r, main) in rates.iter_mut().zip(MAIN) { for (r, &i) in r.iter_mut().zip(main) { *r = rate[i / W].0[i % W]; } }
        // tens of thousands of years from now the main tides change places, and Orekit gives up too
        if rates.iter().zip(MAIN).any(|(r, main)| !r[..main.len()].is_sorted_by(|a, b| a < b)) { rates = [[f64::NAN; 4]; 3]; }
        let mut o = Self { phase: [Lanes([0.0; W]); GROUPS], piece: [[0; W]; GROUPS], after: [Lanes([0.0; W]); GROUPS], rates };
        for g in 0..GROUPS {
            let phase = sum(g, &a.angle);
            for j in 0..W {
                let species = MULTIPLIERS[g][0][j] as usize;
                o.phase[g].0[j] = phase.0[j] + [PI, 0.5 * PI, 0.0][species];
                let knots = &rates[species][..MAIN[species].len()];
                // beyond the main tides, the closest one
                let r = rate[g].0[j].max(knots[0]).min(knots[knots.len() - 1]);
                let i = knots[1..knots.len() - 1].iter().take_while(|&&k| k <= r).count();
                o.piece[g][j] = (FIRST[species] + i) as u8;
                o.after[g].0[j] = r - knots[i];
            }
        }
        o
    }
}

impl Loading {
    /// Reads the sites of a BLQ file.
    pub fn parse(text: &str) -> Result<Vec<Self>, Error> { Self::read(text, &mut Reading::strict()) }

    /// Reads the sites strictly or like Orekit, which passes over a site without a place that can be read, may find no site at all, and divides the digits of the last numbers of a line that has too few.
    pub fn read(text: &str, how: &mut Reading) -> Result<Vec<Self>, Error> {
        let mut sites = Vec::new();
        let mut lines = Lines(text).enumerate();
        while let Some((i, line)) = lines.next() {
            let Some((name, site)) = place(line, i + 1, how) else {
                // the numbers of a site must follow its place
                if line.starts_with("$$") && line.contains("lon/lat:") { how.lost(i + 1, "a place that cannot be read, whose site is lost")?; }
                if numbers::<11>(line).is_some() { how.lost(i + 1, "numbers without a site, which are lost")?; }
                continue;
            };
            // Orekit takes the opposite side of the Earth then
            if site[1].abs() > 90.0 { how.lost(i + 1, "a latitude beyond a pole")?; }
            how.finite(i + 1, Some(site[0] + site[1] + site[2])).ok_or_else(|| how.error(i + 1, line))?;
            let mut rows = [[0.0; 11]; 6];
            for row in &mut rows {
                let (i, line) = lines.next().ok_or_else(|| Error::new(Orekit::UnexpectedEndOfFileAfterLine, [Part::File, Lines(text).count().into()]))?;
                *row = numbers(line).or_else(|| divided(line, i + 1, how)).ok_or_else(|| how.error(i + 1, line))?;
                how.finite(i + 1, row.iter().copied().find(|v| !v.is_finite()).or(Some(0.0))).ok_or_else(|| how.error(i + 1, line))?;
            }
            sites.push(Self::new(name, Geodetic::normalized(to_radians(site[1]), to_radians(site[0]), site[2]), &rows));
        }
        if sites.is_empty() { how.lost(0, "no site")?; }
        Ok(sites)
    }

    fn new(name: String, site: Geodetic, rows: &[[f64; 11]; 6]) -> Self {
        let mut admittance = [[[0.0; 6]; 4]; 3];
        for (column, (species, j)) in COLUMNS.into_iter().enumerate() {
            let scale = AMPLITUDES[MAIN[species][j]].abs();
            for k in 0..3 {
                let (sin, cos) = sin_cos(-to_radians(rows[k + 3][column]));
                admittance[species][j][2 * k] = rows[k][column] * cos / scale;
                admittance[species][j][2 * k + 1] = rows[k][column] * sin / scale;
            }
        }
        Self { name, site, admittance }
    }

    /// Displacement (m) in the Earth frame of a point at this site.
    pub fn displacement(&self, at: &OceanMoment, point: &Geodetic) -> Vector3 {
        let [up, west, south] = self.components(at);
        let ((sin, cos), (sin_lon, cos_lon)) = (sin_cos(point.latitude), sin_cos(point.longitude));
        let north = Vector3::new(-cos_lon * sin, -sin_lon * sin, cos);
        Vector3::combine([up, west, south], [point.zenith(), -Vector3::new(-sin_lon, cos_lon, 0.0), -north])
    }

    /// Displacements up, to the west and to the south (m).
    pub fn components(&self, at: &OceanMoment) -> [f64; 3] {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { self.components_avx2(at) };
        }
        self.components_impl(at)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn components_avx2(&self, at: &OceanMoment) -> [f64; 3] { self.components_impl(at) }

    #[inline(always)]
    fn components_impl(&self, at: &OceanMoment) -> [f64; 3] {
        // coefficients by power, output and piece
        let mut c = [[[0.0; 8]; 6]; 4];
        for (species, main) in MAIN.iter().enumerate() { spline(&at.rates[species][..main.len()], &self.admittance[species], FIRST[species], &mut c); }
        let mut total = [0.0; 3];
        for g in 0..GROUPS {
            let (t, piece) = (at.after[g], &at.piece[g]);
            let value = |k: usize| {
                let c = |power: usize| Lanes::<W>(piece.map(|p| c[power][k][p as usize & 7]));
                ((c(3) * t + c(2)) * t + c(1)) * t + c(0)
            };
            for (k, total) in total.iter_mut().enumerate() {
                let (re, im) = (value(2 * k), value(2 * k + 1));
                let (size, cos) = (hypotenuse(re, im), (at.phase[g] + im.atan2(re)).sin_cos().1);
                for ((amplitude, size), cos) in AMPLITUDES[W * g..].iter().zip(size.0).zip(cos.0) { *total += amplitude * size * cos; }
            }
        }
        total
    }
}

/// `fast::hypot`, without its scaling where that changes nothing.
#[inline(always)]
fn hypotenuse(x: Lanes<W>, y: Lanes<W>) -> Lanes<W> {
    let (a, b) = (x.abs(), y.abs());
    let ordinary = |v: Lanes<W>| v.gt(Lanes::splat(1e-100)) & v.lt(Lanes::splat(1e100));
    if (ordinary(a) & ordinary(b) & (a * 1e8).gt(b) & (b * 1e8).gt(a)).all() { return (x * x + y * y).sqrt(); }
    Lanes(std::array::from_fn(|i| hypot(x.0[i], y.0[i])))
}

/// Natural cubic splines through the values `y` at `x`, as polynomials of the distance to the start of each piece.
#[inline(always)]
fn spline(x: &[f64], y: &[[f64; 6]; 4], first: usize, out: &mut [[[f64; 8]; 6]; 4]) {
    let n = x.len() - 1;
    let h: [f64; 3] = std::array::from_fn(|i| if i < n { x[i + 1] - x[i] } else { 0.0 });
    let (mut mu, mut z) = ([0.0; 4], [[0.0; 6]; 4]);
    for i in 1..n {
        let g = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / g;
        for k in 0..6 {
            z[i][k] = (3.0 * (y[i + 1][k] * h[i - 1] - y[i][k] * (x[i + 1] - x[i - 1]) + y[i - 1][k] * h[i]) / (h[i - 1] * h[i]) - h[i - 1] * z[i - 1][k]) / g;
        }
    }
    let mut next = [0.0; 6];
    for j in (0..n).rev() {
        for k in 0..6 {
            let c = z[j][k] - mu[j] * next[k];
            out[0][k][first + j] = y[j][k];
            out[1][k][first + j] = (y[j + 1][k] - y[j][k]) / h[j] - h[j] * (next[k] + 2.0 * c) / 3.0;
            out[2][k][first + j] = c;
            out[3][k][first + j] = (next[k] - c) / (3.0 * h[j]);
            next[k] = c;
        }
    }
}

/// Name, and longitude, latitude and altitude, of a line like `$$ Onsala,   RADI TANG  lon/lat:  11.9264  57.3958  0.000`.
fn place(line: &str, n: usize, how: &mut Reading) -> Option<(String, [f64; 3])> {
    let (name, rest) = line.strip_prefix("$$")?.trim_start_matches(' ').split_once(',')?;
    let rest = rest.trim_start_matches(blank);
    let rest = rest.strip_prefix("RADI TANG").unwrap_or(rest).trim_start_matches(blank).strip_prefix("lon/lat:")?;
    Some((name.into(), numbers(rest).or_else(|| divided(rest, n, how))?))
}

fn blank(c: char) -> bool { c == '\x0b' || c.is_ascii_whitespace() }

/// `N` numbers from a line that has fewer: Orekit lets its regular expression end each number at any digit. The last numbers are the first ones to be divided.
fn divided<const N: usize>(line: &str, n: usize, how: &mut Reading) -> Option<[f64; N]> {
    // the length of the lines that Orekit can match in some reasonable time
    if line.len() > 1000 { return None; }
    let mut out = [0.0; N];
    if !divide(line, &mut out, &mut BTreeSet::new()) { return None; }
    how.note(n as u32, "a line with too few numbers, whose last ones are divided").ok()?;
    Some(out)
}

/// `failed` holds how many numbers are missing at which lengths of the rest.
fn divide(line: &str, out: &mut [f64], failed: &mut BTreeSet<(usize, usize)>) -> bool {
    let line = line.trim_start_matches(blank);
    let Some((first, others)) = out.split_first_mut() else { return line.is_empty() };
    if failed.contains(&(others.len(), line.len())) { return false; }
    let digits = |at: usize| line[at..].bytes().take_while(u8::is_ascii_digit).count();
    let start = line.starts_with(['+', '-']) as usize;
    let whole = digits(start);
    // where a number can end before its exponent, the longest one first
    let mut ends = Vec::new();
    if line[start + whole..].starts_with('.') {
        let point = start + whole;
        let fraction = digits(point + 1);
        ends.extend((point + 1 + usize::from(whole == 0)..=point + 1 + fraction).rev());
    }
    ends.extend((start + 1..=start + whole).rev());
    for end in ends {
        let mut all = Vec::new();
        if line[end..].starts_with(['e', 'E']) {
            let power = end + 1 + line[end + 1..].starts_with(['+', '-']) as usize;
            all.extend((power + 1..=power + digits(power)).rev());
        }
        for end in all.into_iter().chain([end]) {
            if divide(&line[end..], others, failed) && let Ok(value) = line[..end].parse() { *first = value; return true; }
        }
    }
    failed.insert((others.len(), line.len()));
    false
}

/// Exactly `N` decimal numbers. Fixed columns may touch, as in `-144.1-105.4`.
fn numbers<const N: usize>(mut line: &str) -> Option<[f64; N]> {
    let mut out = [0.0; N];
    for o in &mut out {
        line = line.trim_start_matches(blank);
        let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
        let mut end = line.starts_with(['+', '-']) as usize;
        let whole = digits(&line[end..]);
        end += whole;
        if line[end..].starts_with('.') {
            let fraction = digits(&line[end + 1..]);
            if whole + fraction == 0 { return None; }
            end += 1 + fraction;
        } else if whole == 0 { return None; }
        if line[end..].starts_with(['e', 'E']) {
            let sign = line[end + 1..].starts_with(['+', '-']) as usize;
            let power = digits(&line[end + 1 + sign..]);
            if power > 0 { end += 1 + sign + power; }
        }
        *o = line[..end].parse().ok()?;
        line = &line[end..];
    }
    line.trim_start_matches(blank).is_empty().then_some(out)
}
