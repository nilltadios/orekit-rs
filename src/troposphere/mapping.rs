//! Mapping functions: ratio of the delay along a line of sight to that at zenith.
use super::tables::{GLOBAL_MAPPING, VIENNA_COS, VIENNA_SIN};
use super::itu;
use super::{field_legendre, legendre, linear};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::math::fast::{cos, sin, sin_cos, tan, to_radians, TWO_PI};
use crate::math::scalar::Scalar;
use crate::math::vector::linear_combination;
use std::array::from_fn;
use std::f64::consts::PI;
use std::sync::LazyLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mapping { Niell, Global, Chao, RevisedChao, ViennaOne, ViennaThree }

/// A mapping function at one place: what depends neither on the date nor on the elevation.
#[derive(Clone, Copy, Debug)]
pub struct Site {
    mapping: Mapping,
    point: Geodetic,
    south: bool,
    cos_latitude: f64,
    /// Global: mean (a hydrostatic, a wet) and amplitude. Vienna 3: seasonal terms of b (hydrostatic, wet) and c.
    fits: [[f64; 5]; 4],
}

/// First three coefficients of the hydrostatic and wet functions, or those of the older form by Chao.
enum Shape { Fractions([[f64; 3]; 2], bool), Chao([f64; 2]) }

/// Marini's continued fraction, 1 at zenith.
pub(super) fn fraction([a, b, c]: [f64; 3], sine: f64) -> f64 {
    (1.0 + a / (1.0 + b / (1.0 + c))) / (sine + a / (sine + b / (sine + c)))
}

/// The same with derivatives.
fn field_fraction<T: Scalar>([a, b, c]: [T; 3], sine: T) -> T {
    (a / (b / (c + 1.0) + 1.0) + 1.0) / (a / (b / (c + sine) + sine) + sine)
}

/// Coefficients of the part of the hydrostatic mapping factor due to the height of the station.
const HEIGHT: [f64; 3] = [2.53e-5, 5.49e-3, 1.14e-3];

/// Part of the hydrostatic mapping factor due to the height of the station.
fn height_correction(sine: f64, height: f64) -> f64 {
    let height = if height > 0.0 { height } else { 0.0 };
    ((1.0 / sine) - fraction(HEIGHT, sine)) * (height / 1000.0)
}

impl Site {
    pub fn new(mapping: Mapping, point: Geodetic) -> Self {
        let (s, c) = (sin(point.latitude), cos(point.latitude));
        let fits = match mapping {
            Mapping::Global => global(legendre(s), point.longitude),
            Mapping::ViennaThree => vienna_three(legendre(s), point.longitude),
            _ => [[0.0; 5]; 4],
        };
        // the reference compares the sine with 0 here and the latitude with 0 for the season
        Self { mapping, point, south: s <= 0.0, cos_latitude: c, fits }
    }

    pub fn point(&self) -> &Geodetic { &self.point }

    /// Hydrostatic and wet factors. `day` is the day of the year, see [`super::day_of_year`], and `a` the first
    /// coefficients (hydrostatic, wet), used by the Vienna functions only.
    pub fn factors(&self, elevation: f64, day: f64, a: [f64; 2]) -> [f64; 2] {
        let sine = sin(elevation);
        match self.shape(day, a) {
            Shape::Fractions([h, w], corrected) => {
                let h = fraction(h, sine);
                [if corrected { h + height_correction(sine, self.point.altitude) } else { h }, fraction(w, sine)]
            }
            Shape::Chao([a, b]) => {
                let t = tan(elevation);
                [1.0 / (sine + a / (t + b)), 1.0 / (sine + WET_CHAO[0] / (t + WET_CHAO[1]))]
            }
        }
    }

    fn shape(&self, day: f64, a: [f64; 2]) -> Shape {
        let corrected = |h: [f64; 3], w: [f64; 3]| Shape::Fractions([h, w], true);
        match self.mapping {
            Mapping::Niell => {
                let [mean, amplitude, w] = niell(self.point.latitude);
                let season = cos(2.0 * PI * ((day - first_day(self.point.latitude)) / 365.25));
                corrected(from_fn(|i| mean[i] - amplitude[i] * season), w)
            }
            Mapping::Global => {
                let (season, c) = self.season(day, 1.0, 365.25);
                let [mean, amplitude, ..] = self.fits;
                let a = |i: usize| mean[i] + amplitude[i] * cos(season - self.phase());
                corrected([a(0), 0.0029, c], [a(1), 0.00146, 0.04391])
            }
            Mapping::ViennaOne => {
                let (_, c) = self.season(day, 0.0, 365.0);
                corrected([a[0], 0.0029, c], [a[1], 0.00146, 0.04391])
            }
            Mapping::ViennaThree => {
                let angle = (day / 365.25) * 2.0 * PI;
                let ((s1, c1), (s2, c2)) = (sin_cos(angle), sin_cos(2.0 * angle));
                let [bh, bw, ch, cw] = self.fits.map(|f| f[0] + f[1] * c1 + f[2] * s1 + f[3] * c2 + f[4] * s2);
                Shape::Fractions([[a[0], bh, ch], [a[1], bw, cw]], false)
            }
            Mapping::Chao => Shape::Chao(CHAO),
            Mapping::RevisedChao => Shape::Chao(REVISED_CHAO),
        }
    }

    fn phase(&self) -> f64 { if self.south { PI } else { 0.0 } }

    /// Angle of the season and third hydrostatic coefficient, common to Vienna 1 and the global functions.
    fn season(&self, day: f64, more: f64, year: f64) -> (f64, f64) {
        let [c10, c11] = SEASON[usize::from(self.south)];
        let first = first_day(self.point.latitude);
        let angle = self.phase() + ((day + more - first) / year) * TWO_PI;
        (angle, 0.062 + ((cos(angle) + 1.0) * (c11 / 2.0) + c10) * (1.0 - self.cos_latitude))
    }
}

/// How the third hydrostatic coefficient changes with the latitude, constant and by season, north and south of the equator.
const SEASON: [[f64; 2]; 2] = [[0.001, 0.005], [0.002, 0.007]];

/// The coldest day of the year.
fn first_day(latitude: f64) -> f64 { if latitude < 0.0 { 211.0 } else { 28.0 } }

/// Coefficients of the hydrostatic function by Chao, first and revised, and of the wet one.
const CHAO: [f64; 2] = [0.00143, 0.0445];
const REVISED_CHAO: [f64; 2] = [0.00147, 0.0400];
const WET_CHAO: [f64; 2] = [0.00035, 0.017];

/// The coefficients by Niell at a latitude: the mean and the change by season of the hydrostatic ones, and the wet ones.
fn niell(latitude: f64) -> [[f64; 3]; 3] {
    static LATITUDES: LazyLock<[f64; 5]> = LazyLock::new(|| [15.0, 30.0, 45.0, 60.0, 75.0].map(to_radians));
    static AVERAGE: [[f64; 5]; 3] = [
        [1.2769934e-3, 1.2683230e-3, 1.2465397e-3, 1.2196049e-3, 1.2045996e-3],
        [2.9153695e-3, 2.9152299e-3, 2.9288445e-3, 2.9022565e-3, 2.9024912e-3],
        [62.610505e-3, 62.837393e-3, 63.721774e-3, 63.824265e-3, 64.258455e-3],
    ];
    static AMPLITUDE: [[f64; 5]; 3] = [
        [0.0, 1.2709626e-5, 2.6523662e-5, 3.4000452e-5, 4.1202191e-5],
        [0.0, 2.1414979e-5, 3.0160779e-5, 7.2562722e-5, 11.723375e-5],
        [0.0, 9.0128400e-5, 4.3497037e-5, 84.795348e-5, 170.37206e-5],
    ];
    static WET: [[f64; 5]; 3] = [
        [5.8021897e-4, 5.6794847e-4, 5.8118019e-4, 5.9727542e-4, 6.1641693e-4],
        [1.4275268e-3, 1.5138625e-3, 1.4572752e-3, 1.5007428e-3, 1.7599082e-3],
        [4.3472961e-2, 4.6729510e-2, 4.3908931e-2, 4.4626982e-2, 5.4736038e-2],
    ];
    let l = latitude.abs().clamp(LATITUDES[0], LATITUDES[4]);
    [&AVERAGE, &AMPLITUDE, &WET].map(|rows| rows.each_ref().map(|y| linear(&*LATITUDES, y, l)))
}

fn global(p: [[f64; 10]; 10], longitude: f64) -> [[f64; 5]; 4] {
    let turns: [_; 10] = from_fn(|m| sin_cos(m as f64 * longitude));
    let mut fits = [[0.0; 5]; 4];
    let orders = (0..10).flat_map(|n| (0..=n).map(move |m| (n, m)));
    for ((n, m), row) in orders.zip(&GLOBAL_MAPPING) {
        let (p, (s, c)) = (p[n][m], turns[m]);
        for i in 0..4 { fits[i / 2][i % 2] += (row[2 * i] * p * c + row[2 * i + 1] * p * s) * 1.0e-5; }
    }
    fits
}

fn vienna_three(p: [[f64; 13]; 13], longitude: f64) -> [[f64; 5]; 4] {
    let mut turns = [(0.0, 1.0); 13];
    let (s1, c1) = sin_cos(longitude);
    turns[1] = (s1, c1);
    for m in 2..13 {
        let (s, c) = turns[m - 1];
        turns[m] = (linear_combination([s1, c1], [c, s]), linear_combination([c1, -s1], [c, s]));
    }
    let mut fits = [[0.0; 5]; 4];
    let orders = (0..13).flat_map(|n| (0..=n).map(move |m| (n, m)));
    for (((n, m), a), b) in orders.zip(&VIENNA_COS).zip(&VIENNA_SIN) {
        let (c, s) = (p[n][m] * turns[m].1, p[n][m] * turns[m].0);
        for ((f, a), b) in fits.as_flattened_mut().iter_mut().zip(a).zip(b) { *f += a * c + b * s; }
    }
    fits
}

/// What the mapping factors at a place and date are computed from for any elevation, with derivatives.
pub(super) enum FieldShape<T> {
    /// The three hydrostatic and the three wet coefficients, and the altitude (km) if it changes the hydrostatic factor.
    Fractions([[T; 3]; 2], Option<T>),
    /// The hydrostatic coefficients of the older form by Chao.
    Chao([f64; 2]),
    Itu(itu::Fractions<T>),
    /// The coefficients of both factors, which are the same.
    Same([T; 3]),
    One,
}

impl<T: Scalar> FieldShape<T> {
    /// A mapping function for a day of the year, see [`super::day_of_year`], and with the first coefficients `a`, which only the Vienna functions use.
    pub fn new(mapping: Mapping, point: &FieldGeodetic<T>, day: T, a: [T; 2]) -> Self {
        let latitude = point.latitude;
        let number = |v: f64| T::from(v);
        // below 0 it is taken as 0
        let altitude = Some(if point.altitude.value() < 0.0 { T::ZERO } else { point.altitude } / 1000.0);
        match mapping {
            Mapping::Niell => {
                // Orekit takes the latitude as constant
                let [mean, amplitude, w] = niell(latitude.value());
                let season = Scalar::cos(number(2.0 * PI) * ((day - first_day(latitude.value())) / 365.25));
                Self::Fractions([from_fn(|i| -(season * amplitude[i]) + mean[i]), w.map(number)], altitude)
            }
            Mapping::Global => {
                let (season, phase, c) = field_season(latitude, (day + (1.0 - first_day(latitude.value()))) / 365.25);
                let [mean, amplitude] = field_global(latitude, point.longitude);
                let a = |i: usize| mean[i] + amplitude[i] * Scalar::cos(season - phase);
                Self::Fractions([[a(0), number(0.0029), c], [a(1), number(0.00146), number(0.04391)]], altitude)
            }
            Mapping::ViennaOne => {
                let (_, _, c) = field_season(latitude, (day - first_day(latitude.value())) / 365.0);
                Self::Fractions([[a[0], number(0.0029), c], [a[1], number(0.00146), number(0.04391)]], altitude)
            }
            Mapping::ViennaThree => {
                let angle = number(2.0 * PI) * (day / 365.25);
                let ((s1, c1), (s2, c2)) = (angle.sin_cos(), (angle * 2.0).sin_cos());
                let [bh, bw, ch, cw] = field_vienna_three(latitude, point.longitude).map(|f| f[0] + f[1] * c1 + f[2] * s1 + f[3] * c2 + f[4] * s2);
                Self::Fractions([[a[0], bh, ch], [a[1], bw, cw]], None)
            }
            Mapping::Chao => Self::Chao(CHAO),
            Mapping::RevisedChao => Self::Chao(REVISED_CHAO),
        }
    }

    /// Hydrostatic and wet factors at an elevation, whose derivatives may be others: `lift` turns the numbers of the place into such ones.
    pub fn factors<U: Scalar>(self, elevation: U, lift: impl Fn(T) -> U + Copy) -> [U; 2] {
        let sine = || Scalar::sin(elevation);
        match self {
            Self::Fractions(k, altitude) => {
                let sine = sine();
                let [h, w] = k.map(|k| field_fraction(k.map(lift), sine));
                [altitude.map_or(h, |altitude| h + (sine.inverse() - field_fraction(HEIGHT.map(U::from), sine)) * lift(altitude)), w]
            }
            Self::Chao(h) => {
                let (sine, tan) = (sine(), elevation.tan());
                [h, WET_CHAO].map(|[a, b]| (sine + (tan + b).inverse() * a).inverse())
            }
            Self::Itu(k) => k.map(lift).factors(elevation),
            Self::Same(k) => [field_fraction(k.map(lift), sine()); 2],
            Self::One => [U::ONE; 2],
        }
    }
}

/// Angle of the season, the part of it that depends on the hemisphere, and the third hydrostatic coefficient; for a time in years since the coldest day.
fn field_season<T: Scalar>(latitude: T, years: T) -> (T, T, T) {
    let south = sin(latitude.value()) <= 0.0;
    let ([c10, c11], phase) = (SEASON[usize::from(south)], T::from(if south { PI } else { 0.0 }));
    let angle = phase + years * TWO_PI;
    (angle, phase, (T::from(c11 / 2.0) * (Scalar::cos(angle) + 1.0) + T::from(c10)) * (-Scalar::cos(latitude) + 1.0) + T::from(0.062))
}

/// The hydrostatic and wet first coefficients: their means, and how much they change with the season.
fn field_global<T: Scalar>(latitude: T, longitude: T) -> [[T; 2]; 2] {
    let p: [[T; 10]; 10] = field_legendre(Scalar::sin(latitude));
    let turns: [_; 10] = from_fn(|m| (longitude * m as f64).sin_cos());
    let mut fits = [[T::ZERO; 2]; 2];
    let orders = (0..10).flat_map(|n| (0..=n).map(move |m| (n, m)));
    for ((n, m), row) in orders.zip(&GLOBAL_MAPPING) {
        let (p, (s, c)) = (p[n][m], turns[m]);
        for (i, fit) in fits.as_flattened_mut().iter_mut().enumerate() { *fit = *fit + (p * row[2 * i] * c + p * row[2 * i + 1] * s) * 1.0e-5; }
    }
    fits
}

/// The seasonal terms of the hydrostatic and wet second coefficients, then of the third ones.
fn field_vienna_three<T: Scalar>(latitude: T, longitude: T) -> [[T; 5]; 4] {
    let p: [[T; 13]; 13] = field_legendre(Scalar::sin(latitude));
    let (s1, c1) = longitude.sin_cos();
    let mut turns = [T::ZERO.sin_cos(); 13];
    turns[1] = (s1, c1);
    for m in 2..13 {
        let (s, c) = turns[m - 1];
        turns[m] = (T::combine([s1, c1], [c, s]), T::combine([c1, -s1], [c, s]));
    }
    let mut fits = [[T::ZERO; 5]; 4];
    let orders = (0..13).flat_map(|n| (0..=n).map(move |m| (n, m)));
    for (((n, m), a), b) in orders.zip(&VIENNA_COS).zip(&VIENNA_SIN) {
        let (c, s) = (p[n][m] * turns[m].1, p[n][m] * turns[m].0);
        for ((f, a), b) in fits.as_flattened_mut().iter_mut().zip(a).zip(b) { *f = *f + (c * *a + s * *b); }
    }
    fits
}
