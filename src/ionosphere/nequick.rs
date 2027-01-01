//! NeQuick: electron density by date and place, and its integral along a ray.
use super::tables::{CCIR_F2, CCIR_M3, MODIP_GALILEO, MODIP_ITU};
use super::{Path, ToEarth};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Orekit};
use crate::math::fast::{atan2, cos, exp, log, max, min, pow, sin, sin_cos, to_degrees, to_radians, TWO_PI};
use crate::math::vector::linear_combination;
use crate::time::{Epoch, Scale, TimeOffset, Utc};
use std::array::from_fn;
use std::f64::consts::{FRAC_PI_2, PI};
use std::ops::{Add, Div, Mul, Sub};

mod partials;

/// Radius of the Earth in the model (m).
const RE: f64 = 6371200.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Version {
    /// With the three coefficients of the effective ionization level that Galileo satellites broadcast.
    Galileo([f64; 3]),
    /// NeQuick 2 of ITU-R P.531, with the solar flux F10.7.
    Itu(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NeQuick(pub Version);

/// What depends only on the date.
#[derive(Clone, Debug)]
pub struct Day {
    date: Epoch,
    month: usize,
    /// Hours of the day in UTC.
    hours: f64,
    /// Sine and cosine of the declination of the Sun, and of multiples of the hour angle.
    declination: (f64, f64), turns: [(f64, f64); 6],
    /// The coefficients, if they are the same everywhere.
    fixed: Option<Series>,
}

/// Coefficients for a date and an ionization level.
#[derive(Clone, Debug)]
struct Series { level: f64, sunspots: f64, terms: Terms }

#[derive(Clone, Debug)]
struct Terms { f2: [f64; 76], m3: [f64; 49] }

/// Sines and cosines of the first multiples of an angle.
fn multiples<const N: usize>(angle: f64) -> [(f64, f64); N] {
    let first @ (s0, c0) = sin_cos(angle);
    let mut all = [first; N];
    for i in 1..N {
        let (s, c) = all[i - 1];
        all[i] = (linear_combination([s0, c0], [c, s]), linear_combination([c0, -s0], [c, s]));
    }
    all
}

fn clip_exp(x: f64) -> f64 { if x > 80.0 { 5.5406E34 } else if x < -80.0 { 1.8049E-35 } else { exp(x) } }

/// Goes smoothly from `b` to `a` as `x` grows through 0.
fn join(a: f64, b: f64, steepness: f64, x: f64) -> f64 {
    let e = clip_exp(steepness * x);
    (a * e + b) / (e + 1.0)
}

/// Density at height `h` of an Epstein layer, as a function of its amplitude.
fn epstein(peak: f64, thickness: f64, h: f64) -> impl Fn(f64) -> f64 {
    let e = clip_exp((h - peak) / thickness);
    let square = (1.0 + e) * (1.0 + e);
    move |amplitude| amplitude * e / square
}

/// Interpolates each term of a table between solar activities and sums its harmonics of the time of day.
#[inline(always)]
fn harmonics<const N: usize>(rows: &[[f64; N]], low: f64, high: f64, turns: &[(f64, f64); 6]) -> [f64; N] {
    let (first, others) = rows.split_at(2);
    let mut sums = from_fn(|i| low * first[0][i] + high * first[1][i]);
    for (k, row) in others.chunks_exact(2).enumerate() {
        let turn = if k % 2 == 0 { turns[k / 2].0 } else { turns[k / 2].1 };
        for i in 0..N { sums[i] += (low * row[0][i] + high * row[1][i]) * turn; }
    }
    sums
}

impl Series {
    fn new(day: &Day, level: f64) -> Self { Self::of(day.month, &day.turns, level) }

    fn of(month: usize, turns: &[(f64, f64); 6], level: f64) -> Self {
        let sunspots = (167273.0 + (level - 63.7) * 1123.6).sqrt() - 408.99;
        let high = sunspots * 0.01;
        Self { level, sunspots, terms: Terms::new(month, turns, 1.0 - high, high) }
    }
}

impl Terms {
    /// From the shares of low and high solar activity.
    fn new(month: usize, turns: &[(f64, f64); 6], low: f64, high: f64) -> Self {
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            // SAFETY: AVX2 support was just checked
            return unsafe { Self::new_avx2(month, turns, low, high) };
        }
        Self::new_impl(month, turns, low, high)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn new_avx2(month: usize, turns: &[(f64, f64); 6], low: f64, high: f64) -> Self { Self::new_impl(month, turns, low, high) }

    #[inline(always)]
    fn new_impl(month: usize, turns: &[(f64, f64); 6], low: f64, high: f64) -> Self {
        let i = month - 1;
        Self { f2: harmonics(&CCIR_F2[i * 26..(i + 1) * 26], low, high, turns), m3: harmonics(&CCIR_M3[i * 18..(i + 1) * 18], low, high, turns) }
    }
}

/// Sums a series in the sine of the modified dip, then in the cosine of the latitude and multiples of the longitude.
/// `counts` are the numbers of terms for each multiple.
fn spherical(coefficients: &[f64], counts: &[usize], sine: f64, cosine: f64, longitudes: &[(f64, f64); 8]) -> f64 {
    let mut powers = [1.0; 12];
    for i in 1..12 { powers[i] = sine * powers[i - 1]; }
    let (first, mut rest) = coefficients.split_at(counts[0]);
    let mut sum = first[0];
    for (m, k) in powers.iter().zip(first).skip(1) { sum += m * k; }
    let mut c = cosine;
    for (&(sin, cos), &n) in longitudes.iter().zip(&counts[1..]) {
        let (terms, next) = rest.split_at(2 * n);
        let (cos, sin) = (c * cos, c * sin);
        for (m, k) in powers.iter().zip(terms.as_chunks::<2>().0) {
            sum += m * cos * k[0];
            sum += m * sin * k[1];
        }
        rest = next;
        c *= cosine;
    }
    sum
}

/// Layers of the ionosphere at one place and date. Heights in km, densities in 1e11 per m3, frequencies in MHz.
struct Profile {
    sunspots: f64, fo_f2: f64, nm_f2: f64, hm_f2: f64, hm_f1: f64,
    /// Thickness of the F2 layer below its peak, and of F1 above and below, and of E above.
    b2: f64, b1_top: f64, b1_bottom: f64, be_top: f64,
    amplitudes: [f64; 3],
}

const HM_E: f64 = 120.0;
const BE_BOTTOM: f64 = 5.0;

impl Profile {
    fn new(day: &Day, series: &Series, latitude: f64, longitude: f64, modip: f64) -> Self {
        let fo_e = Self::fo_e(day, series.level, latitude, longitude);
        let nm_e = 0.124 * fo_e * fo_e;
        let turns = multiples(longitude);
        let (sine, cosine) = (sin(to_radians(modip)), cos(latitude));
        let fo_f2 = spherical(&series.terms.f2, &[12, 12, 9, 5, 2, 1, 1, 1, 1], sine, cosine, &turns);
        let m = spherical(&series.terms.m3, &[7, 8, 6, 3, 2, 1, 1], sine, cosine, &turns);
        let nm_f2 = 0.124 * fo_f2 * fo_f2;
        let hm_f2 = Self::hm_f2(fo_f2 / fo_e, fo_e, m);
        let fo_f1 = Self::fo_f1(fo_e, fo_f2);
        // Orekit has another formula for a frequency of 0, but does not use its result
        let nm_f1 = 0.124 * fo_f1 * fo_f1;
        let hm_f1 = 0.5 * (hm_f2 + HM_E);
        let slope = 0.01 * clip_exp(-3.467 + 0.857 * log(fo_f2 * fo_f2) + 2.02 * log(m));
        let b1_bottom = 0.5 * (hm_f1 - HM_E);
        let mut p = Self {
            sunspots: series.sunspots, fo_f2, nm_f2, hm_f2, hm_f1, b2: 0.385 * nm_f2 / slope, b1_top: 0.3 * (hm_f2 - hm_f1), b1_bottom,
            be_top: max(b1_bottom, 7.0), amplitudes: [0.0; 3],
        };
        p.amplitudes = p.layer_amplitudes(nm_e, nm_f1, fo_f1);
        p
    }

    /// Critical frequency of the E layer, from the height of the Sun and the season.
    fn fo_e(day: &Day, level: f64, latitude: f64, longitude: f64) -> f64 {
        let local = day.hours + longitude / to_radians(15.0);
        let ((sl, cl), (sd, cd)) = (sin_cos(latitude), day.declination);
        let c = sl * sd + cl * cd * cos((PI / 12.0) * (12.0 - local));
        let zenith = to_degrees(atan2((1.0 - c * c).sqrt(), c));
        let effective = to_radians(join(90.0 - 0.24 * clip_exp(20.0 - 0.2 * zenith), zenith, 12.0, zenith - 86.23292796211615));
        let e = clip_exp(0.3 * to_degrees(latitude));
        let k = 1.112 - 0.019 * (day.season() * ((e - 1.0) / (e + 1.0)));
        (k * k * level.sqrt() * pow(cos(effective), 0.6) + 0.49).sqrt()
    }

    /// Height of the F2 peak from the ratio of critical frequencies and the transmission factor.
    fn hm_f2(ratio: f64, fo_e: f64, m: f64) -> f64 {
        let ratio = join(ratio, 1.75, 20.0, ratio - 1.75);
        let delta = -0.012 + if fo_e >= 1e-30 { 0.253 / (ratio - 1.215) } else { 0.0 };
        let m2 = m * m;
        ((1490.0 * m * ((0.0196 * m2 + 1.0) / (1.2967 * m2 - 1.0)).sqrt()) / (m + delta)) - 176.0
    }

    fn fo_f1(fo_e: f64, fo_f2: f64) -> f64 {
        let a = join(1.4 * fo_e, 0.0, 1000.0, fo_e - 2.0);
        let b = join(0.0, a, 1000.0, fo_e - a);
        join(b, 0.85 * b, 60.0, 0.85 * fo_f2 - b)
    }

    /// Amplitudes of the F2, F1 and E layers such that their sum has the wanted peaks.
    fn layer_amplitudes(&self, nm_e: f64, nm_f1: f64, fo_f1: f64) -> [f64; 3] {
        let f2 = 4.0 * self.nm_f2;
        let f2_at_e = epstein(self.hm_f2, self.b2, HM_E)(f2);
        if fo_f1 < 0.5 { return [f2, 0.0, 4.0 * (nm_e - f2_at_e)]; }
        let f2_at_f1 = epstein(self.hm_f2, self.b2, self.hm_f1)(f2);
        let (e_at_f1, f1_at_e) = (epstein(HM_E, self.be_top, self.hm_f1), epstein(self.hm_f1, self.b1_bottom, HM_E));
        let (mut f1, mut e) = (0.0, 4.0 * nm_e);
        for _ in 0..5 {
            f1 = 4.0 * (nm_f1 - f2_at_f1 - e_at_f1(e));
            f1 = join(f1, 0.8 * nm_f1, 1.0, f1 - 0.8 * nm_f1);
            e = 4.0 * (nm_e - f1_at_e(f1) - f2_at_e);
        }
        [f2, f1, join(e, 0.05, 60.0, e - 0.005)]
    }

    /// Thickness of the three layers on the side of a height.
    fn thickness(&self, h: f64) -> [f64; 3] {
        [self.b2, if h > self.hm_f1 { self.b1_top } else { self.b1_bottom }, if h > HM_E { self.be_top } else { BE_BOTTOM }]
    }
}

impl NeQuick {
    /// What the model needs to know about a date.
    pub fn day(&self, utc: &Utc, date: Epoch) -> Day {
        let now = Scale::Utc(utc).to_date_time(date);
        let hours = (TimeOffset::new(now.hour as i64 * 3600 + now.minute as i64 * 60, 0) + now.second).to_f64() / 3600.0;
        let month = now.date.month as usize;
        let t = 30.5 * month as f64 - 15.0 + (18.0 - hours) / 24.0;
        let anomaly = to_radians(0.9856 * t - 3.289);
        let sine = 0.39782 * sin(anomaly + to_radians(1.916 * sin(anomaly) + 0.020 * sin(2.0 * anomaly) + 282.634));
        let turns = multiples(to_radians(15.0 * hours) - PI);
        let fixed = match self.0 { Version::Itu(flux) => Some(Series::of(month, &turns, flux)), Version::Galileo(_) => None };
        Day { date, month, hours, declination: (sine, (1.0 - sine * sine).sqrt()), turns, fixed }
    }

    /// Electron density (per m3) at an ionization level: for Galileo the effective one, for ITU the solar flux.
    pub fn density_at_level(&self, day: &Day, level: f64, p: &Geodetic) -> f64 {
        self.density_with(day, &Series::new(day, level), p, self.modip(p.latitude, p.longitude))
    }

    /// Electron density (per m3).
    pub fn density(&self, day: &Day, p: &Geodetic) -> f64 {
        let modip = self.modip(p.latitude, p.longitude);
        match (&day.fixed, self.0) {
            (Some(series), _) => self.density_with(day, series, p, modip),
            (None, Version::Itu(level)) => self.density_with(day, &Series::new(day, level), p, modip),
            (None, Version::Galileo(a)) => {
                let level = if a == [0.0; 3] { 63.7 } else { (a[0] + modip * (a[1] + modip * a[2])).clamp(0.0, 400.0) };
                self.density_with(day, &Series::new(day, level), p, modip)
            }
        }
    }

    fn density_with(&self, day: &Day, series: &Series, p: &Geodetic, modip: f64) -> f64 {
        let profile = Profile::new(day, series, p.latitude, p.longitude, modip);
        let h = p.altitude / 1000.0;
        (if h <= profile.hm_f2 { self.bottom(h, &profile) } else { self.top(h, day.month, &profile) }) * 1.0e11
    }

    /// Density below the F2 peak: the sum of three layers.
    fn bottom(&self, h: f64, p: &Profile) -> f64 {
        let thickness = p.thickness(h);
        let galileo = matches!(self.0, Version::Galileo(_));
        let clipped = if galileo && h < 100.0 { 100.0 } else { h };
        let fade = clip_exp(10.0 / (1.0 + (clipped - p.hm_f2).abs()));
        let peaks = [p.hm_f2, p.hm_f1, HM_E];
        let (mut s, mut ds) = ([0.0; 3], [0.0; 3]);
        for i in 0..3 {
            let mut x = (clipped - peaks[i]) / thickness[i];
            if i > 0 { x *= fade; }
            if !galileo && h < 90.0 { x = x * (5.0 + 90.0 - h) / 5.0; }
            if x.abs() > 25.0 { continue; }
            let e = clip_exp(x);
            s[i] = p.amplitudes[i] * (e / ((1.0 + e) * (1.0 + e)));
            ds[i] = 1.0 / thickness[i] * ((1.0 - e) / (1.0 + e));
        }
        let sum = s[0] + s[1] + s[2];
        if !galileo || h >= 100.0 { return sum; }
        let bc = 1.0 - 10.0 * (linear_combination(s, ds) / sum);
        let z = 0.1 * (h - 100.0);
        sum * clip_exp(1.0 - bc * z - clip_exp(-z))
    }

    fn top(&self, h: f64, month: usize, p: &Profile) -> f64 {
        let dh = h - p.hm_f2;
        let h0 = self.topside_thickness(month, p);
        let z = dh / (h0 * (1.0 + (100.0 * 0.125 * dh) / (100.0 * h0 + 0.125 * dh)));
        let e = clip_exp(z);
        if e > 1.0e11 { 4.0 * p.nm_f2 / e } else { (4.0 * p.nm_f2 * e) / ((1.0 + e) * (1.0 + e)) }
    }

    fn topside_thickness(&self, month: usize, p: &Profile) -> f64 {
        if let Version::Itu(_) = self.0 {
            let k = -0.0538 * p.fo_f2 - 0.00664 * p.hm_f2 + 0.113 * p.hm_f2 / p.b2 + 0.00257 * p.sunspots + 3.22;
            return p.b2 * join(k, 1.0, 2.0, k - 1.0);
        }
        let ka = if (4..10).contains(&month) { 6.705 - 0.014 * p.sunspots - 0.008 * p.hm_f2 } else {
            let ratio = p.hm_f2 / p.b2;
            -7.77 + 0.097 * ratio * ratio + 0.153 * p.nm_f2
        };
        let kb = join(ka, 2.0, 1.0, ka - 2.0);
        let kb = join(8.0, kb, 1.0, kb - 8.0);
        let ha = kb * p.b2;
        let x = 0.01 * (ha - 150.0);
        ha / ((0.041163 * x - 0.183981) * x + 1.424472)
    }

    /// Columns and rows of the grid of modified dips.
    fn cells(&self) -> (f64, f64) { match self.0 { Version::Galileo(_) => (36.0, 36.0), Version::Itu(_) => (180.0, 180.0) } }

    /// A value of this grid.
    fn node(&self, i: usize, j: usize) -> f64 { f64::from(match self.0 { Version::Galileo(_) => MODIP_GALILEO[i][j], Version::Itu(_) => modip_itu(i, j) }) / 100.0 }

    /// Modified dip latitude (degrees), by interpolation of third order in a grid.
    pub fn modip(&self, latitude: f64, longitude: f64) -> f64 {
        let (columns, rows) = self.cells();
        let x = (latitude + FRAC_PI_2) / (PI / rows) + 1.0;
        // at the poles Orekit does not look at the longitude
        if x < 1.0 { return -90.0; }
        if x >= rows + 1.0 { return 90.0; }
        let mut y = (longitude + PI) / (TWO_PI / columns) + 1.0;
        if x.is_nan() || !(y.abs() < 1.0e5) { return f64::NAN; }
        while y < 1.0 { y += columns; }
        while y >= columns + 1.0 { y -= columns; }
        let (i, j) = (x.floor(), y.floor());
        let (dx, dy, i, j) = (x - i, y - j, i as usize, j as usize);
        third_order(from_fn(|b| third_order(from_fn(|a| self.node(i + a - 1, j + b - 1)), dx)), dy)
    }

    /// Why there is no content between two places, or no density at one: with numbers the sum did not converge, which ends at some point for Galileo alone.
    #[cold]
    pub(super) fn fault(&self, numbers: bool) -> Error {
        if numbers && let Version::Galileo(_) = self.0 { Orekit::StecIntegrationDidNotConverge.into() } else { Error::unchecked("a place that is no number") }
    }

    /// Electron content (TECU) between a receiver and a satellite, NaN where the sum does not converge.
    pub fn content(&self, day: &Day, receiver: &Geodetic, satellite: &Geodetic) -> f64 {
        let ray = Ray::new(receiver, satellite);
        match self.0 { Version::Galileo(_) => self.content_galileo(day, &ray), Version::Itu(_) => self.content_itu(day, &ray) }
    }

    /// Sum of densities at the points of Gauss's method with `n` intervals.
    fn sum(&self, day: &Day, ray: &Ray, n: usize, from: f64, to: f64) -> (f64, f64) {
        let step = (to - from) / n as f64;
        let g = 0.5773502691896 * step;
        let start = from + (step - g) * 0.5;
        let mut sum = 0.0;
        for i in 0..n {
            for shift in [0.0, g] { sum += self.density(day, &ray.at(start + i as f64 * step + shift)); }
        }
        (sum, step)
    }

    fn content_galileo(&self, day: &Day, ray: &Ray) -> f64 {
        let tolerance = if ray.receiver < 1.0e6 { 0.001 } else { 0.01 };
        let integral = |n| { let (sum, step) = self.sum(day, ray, n, ray.s1, ray.s2); 0.5 * step * sum };
        let mut n = 16;
        let (mut a, mut b) = (integral(8), integral(n));
        while (b - a).abs() > tolerance * a.abs() {
            n *= 2;
            // Orekit gives up here
            if n > 8 << 19 { return f64::NAN; }
            (a, b) = (b, integral(n));
        }
        (b + ((b - a) / 15.0)) * 1.0e-16
    }

    fn content_itu(&self, day: &Day, ray: &Ray) -> f64 {
        let at = |h: f64| ((RE + h) * (RE + h) - ray.perigee * ray.perigee).sqrt();
        let piece = |eps, from, to| self.integrate(day, ray, eps, from, to);
        let (low, high) = (ray.receiver < 1.0e6, ray.receiver < 2.0e6);
        match (ray.satellite <= 2.0e6, low, high) {
            (true, false, _) | (false, _, false) => piece(1.0e-3, ray.s1, ray.s2),
            (true, true, _) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), ray.s2),
            (false, false, true) => piece(1.0e-3, ray.s1, at(2.0e6)) + piece(1.0e-3, at(2.0e6), ray.s2),
            (false, true, true) => piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), at(2.0e6)) + piece(1.0e-2, at(2.0e6), ray.s2),
        }
    }

    fn integrate(&self, day: &Day, ray: &Ray, eps: f64, from: f64, to: f64) -> f64 {
        let (mut a, mut b) = (f64::NAN, f64::NAN);
        let mut n = 8;
        while n <= 1024 {
            let (sum, step) = self.sum(day, ray, n, from, to);
            (a, b) = (b, sum * 0.5 * step);
            if (a - b).abs() <= (a * eps).abs() { break; }
            n *= 2;
        }
        (b + (b - a) / 15.0) / 1.0e16
    }

    /// Delay (m) of a signal of some frequency (Hz).
    pub fn path_delay(&self, earth: &Ellipsoid, to_earth: &ToEarth, day: &Day, path: &Path, frequency: f64) -> f64 {
        path.delay(|p, _| 40.3e16 / (frequency * frequency) * self.content(day, &path.base, &earth.geodetic(to_earth.position(p))))
    }
}

impl Day {
    pub fn date(&self) -> Epoch { self.date }

    fn season(&self) -> f64 { match self.month { 1 | 2 | 11 | 12 => -1.0, 3 | 4 | 9 | 10 => 0.0, _ => 1.0 } }
}

/// The grid of ITU has one line less on each side than the interpolation needs: the lines beyond a pole are those
/// before it, half a turn away, and columns repeat after a turn.
fn modip_itu(i: usize, j: usize) -> i16 {
    let j = match j { 0 => 180, 182 => 2, j => j };
    let across = |j: usize| (if j == 181 { 1 } else { j } + 89) % 180;
    match i { 0 => MODIP_ITU[1][across(j)], 182 => MODIP_ITU[179][across(j)], _ => MODIP_ITU[i - 1][j - 1] }
}

fn third_order(z: [f64; 4], x: f64) -> f64 {
    if x < 5e-11 { return z[1]; }
    let d = 2.0 * x - 1.0;
    let [a0, a1, a2, a3] = third_order_terms(z);
    0.0625 * (a0 + d * (a1 + d * (a2 + d * a3)))
}

/// Coefficients of the polynomial through four values.
fn third_order_terms<T: Copy + Add<Output = T> + Sub<Output = T> + Mul<f64, Output = T> + Div<f64, Output = T>>([z1, z2, z3, z4]: [T; 4]) -> [T; 4] {
    let (g1, g2, g3, g4) = (z3 + z2, z3 - z2, z4 + z1, (z4 - z1) / 3.0);
    [g1 * 9.0 - g3, g2 * 9.0 - g4, g3 - g1, g4 - g2]
}

/// The straight line from a receiver to a satellite, given by its point closest to the centre of the Earth.
struct Ray {
    /// Heights (m).
    receiver: f64, satellite: f64,
    /// Distances from the closest point to the receiver and the satellite, and its own distance from the centre.
    s1: f64, s2: f64, perigee: f64,
    latitude: f64, longitude: f64,
    turn: (f64, f64),
    /// Sine and cosine of the azimuth of the satellite from the closest point.
    azimuth: (f64, f64),
}

impl Ray {
    fn new(receiver: &Geodetic, satellite: &Geodetic) -> Self {
        const SMALL: f64 = 1.0e-10;
        let polar = |latitude: f64| (latitude.abs() - 0.5 * PI).abs() < SMALL;
        let (r1, r2) = (RE + receiver.altitude, RE + satellite.altitude);
        let ((s_sat, c_sat), (s_rec, c_rec)) = (sin_cos(satellite.latitude), sin_cos(receiver.latitude));
        let (sl, cl) = sin_cos(satellite.longitude - receiver.longitude);
        // angle at the centre of the Earth, then zenith angle at the receiver
        let cos_d = min(s_rec * s_sat + c_rec * c_sat * cl, 1.0);
        let (east, north) = (c_sat * sl, s_sat * c_rec - c_sat * s_rec * cl);
        let sin_d = (east * east + north * north).sqrt();
        let (u, v) = (r2 * sin_d, r2 * cos_d - r1);
        let inverse = 1.0 / (u * u + v * v).sqrt();
        let (sin_z, cos_z) = (u * inverse, v * inverse);
        let perigee = r1 * sin_z;
        let vertical = sin_z.abs() < SMALL;

        let (latitude, longitude) = if polar(receiver.latitude) {
            (atan2(u, v).copysign(receiver.latitude), satellite.longitude + PI)
        } else if vertical { (receiver.latitude, receiver.longitude) } else {
            let sin_az = sl * c_sat / sin_d;
            let cos_az = (s_sat - cos_d * s_rec) / (sin_d * c_rec);
            let s = s_rec * sin_z - c_rec * cos_z * cos_az;
            let c = (1.0 - s * s).sqrt();
            let longitude = if c < SMALL { 0.0 } else { atan2(-sin_az * cos_z / c, (sin_z - s_rec * s) / (c_rec * c)) + receiver.longitude };
            (atan2(s, c), longitude)
        };
        let turn @ (s, c) = sin_cos(latitude);
        let (sl, cl) = sin_cos(satellite.longitude - longitude);
        // at a pole Orekit computes this angle in another way, but does not use it
        let cos_psi = s * s_sat + c * c_sat * cl;
        let (s_psi, c_psi) = sin_cos(atan2((1.0 - cos_psi * cos_psi).sqrt(), cos_psi));
        let azimuth = if polar(latitude) || vertical || s_psi.abs() < SMALL { (0.0, -1f64.copysign(latitude)) } else {
            (c_sat * sl / s_psi, (s_sat - s * c_psi) / (c * s_psi))
        };
        let along = |r: f64| (r * r - perigee * perigee).sqrt();
        Self { receiver: receiver.altitude, satellite: satellite.altitude, s1: along(r1), s2: along(r2), perigee, latitude, longitude, turn, azimuth }
    }

    /// The point at some distance from the closest one.
    fn at(&self, s: f64) -> Geodetic {
        let height = (s * s + self.perigee * self.perigee).sqrt() - RE;
        if self.perigee < 1.0 { return Geodetic::normalized(self.latitude, self.longitude, height); }
        let tan = s / self.perigee;
        let cos = 1.0 / (1.0 + tan * tan).sqrt();
        let sin = tan * cos;
        let (sp, cp) = self.turn;
        let sin_latitude = sp * cos + cp * sin * self.azimuth.1;
        Geodetic::normalized(atan2(sin_latitude, (1.0 - sin_latitude * sin_latitude).sqrt()),
            atan2(sin * self.azimuth.0 * cp, cos - sp * sin_latitude) + self.longitude, height)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn modip_handles_unwrapped_angles_and_poles() {
        let model = NeQuick(Version::Galileo([0.0; 3]));
        assert_eq!(model.modip(0.5, 10.5).to_bits(), 0x404688aa633a1a71);
        assert_eq!(model.modip(10.5, 0.5), 90.0);
        assert_eq!(model.modip(-2.0, 10.5), -90.0);
        assert_eq!(model.modip(-2.0, f64::INFINITY), -90.0);
        assert!(model.modip(0.5, f64::INFINITY).is_nan());
        assert!(model.modip(f64::NAN, 0.5).is_nan());
        let f = model.field_modip(Gradient::<1>::constant(0.5), Gradient::<1>::constant(10.5));
        assert_eq!(f.v.to_bits(), 0x404688aa633a1a71);
    }
}
