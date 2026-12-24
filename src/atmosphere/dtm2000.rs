//! Density by DTM2000 (Bruinsma, Thuillier and Barlier, 2003).
use super::dtm_tables::DTM;
use crate::ellipsoid::Geodetic;
use crate::math::fast::{cos, exp, log, sin_cos};

/// Solar flux F10.7 and its mean, magnetic index Kp over 3 and 24 hours, each with the lag of the model.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Indices { pub flux: f64, pub mean_flux: f64, pub kp3: f64, pub kp24: f64 }

/// A value for each row of the table: exospheric temperature, H, He, O, N2, O2, N, temperature and its gradient at 120 km.
pub(super) type Row = [f64; 9];

/// Thermal diffusion, molecular mass and mass of a molecule for H, He, O, N2, O2 and N.
pub(super) const GASES: [(f64, f64, f64); 6] = [(-0.40, 1.0, 1.6606e-24), (-0.38, 4.0, 6.6423e-24), (0.0, 16.0, 26.569e-24), (0.0, 28.0, 46.4958e-24),
    (0.0, 32.0, 53.1381e-24), (0.0, 14.0, 23.2479e-24)];
/// Only some rows have flux change the periodic terms.
pub(super) const COUPLED: Row = [1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0];

/// What only depends on the day of the year; kept between points of one day.
pub struct Season {
    day: i32,
    /// Coefficients by term, with those for the season changed.
    pub(super) a: [Row; 97],
    /// Yearly and half-yearly waves, symmetric and then antisymmetric about the equator.
    pub(super) waves: [Row; 4],
}

impl Season {
    pub fn new(day: i32) -> Self {
        let mut a: [Row; 97] = std::array::from_fn(|k| std::array::from_fn(|i| DTM[i][k]));
        // these terms change sign between the winter and the summer half of the year
        for k in [74, 77, 78, 88, 89, 90, 91] {
            for v in &mut a[k][7..] {
                *v = match day {
                    ..59 | 285.. => -*v,
                    59..=99 => 2.0 * *v * ((day - 59) as f64 / 40.0) - *v,
                    100..=243 => *v,
                    244..=284 => *v - 2.0 * *v * ((day - 244) as f64 / 40.0),
                };
            }
        }
        const YEAR: f64 = 0.017214206;
        const HALF: f64 = 0.034428412;
        let waves = [(YEAR, 11), (HALF, 14), (YEAR, 18), (HALF, 20)].map(|(rate, k)| a[k].map(|phase| cos(rate * (day as f64 - phase))));
        Self { day, a, waves }
    }

    pub fn day(&self) -> i32 { self.day }
}

/// Density (kg/m3) at a point with a local hour angle (rad; 0 at midnight); NaN below 120 km.
pub fn density(season: &Season, at: &Geodetic, hour_angle: f64, indices: &Indices) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        // SAFETY: the processor has AVX2
        return unsafe { density_avx2(season, at, hour_angle, indices) };
    }
    density_impl(season, at, hour_angle, indices)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn density_avx2(season: &Season, at: &Geodetic, hour_angle: f64, indices: &Indices) -> f64 { density_impl(season, at, hour_angle, indices) }

#[inline(always)]
fn density_impl(season: &Season, at: &Geodetic, hour_angle: f64, indices: &Indices) -> f64 {
    if !(at.altitude >= 120000.0) { return f64::NAN; }
    const RADIUS: f64 = 6356.77;
    const BASE: f64 = 120.0;
    let km = at.altitude / 1000.0;
    let g = changes(season, at, hour_angle, indices);
    let first = &season.a[1];
    let top = first[0] * (1.0 + g[0]);
    let t120 = first[7] + g[7];
    let sigma = (first[8] + g[8]) / (top - t120);
    let height = sigma * ((km - BASE) * ((RADIUS + BASE) / (RADIUS + km)));
    let t = top - (top - t120) * exp(-height);
    let ratio = 1.0 + BASE / RADIUS;
    let scale = 980.665 / (ratio * ratio) / (sigma * 831.4 * top);
    let cooling = log(t120 / t);
    let mut rho = 0.0;
    for (i, (diffusion, mass, molecule)) in GASES.into_iter().enumerate() {
        let gamma = mass * scale;
        rho += first[i + 1] * exp(g[i + 1]) * exp(cooling * (1.0 + diffusion + gamma) - height * gamma) * molecule;
    }
    rho * 1000.0
}

/// The function G of the model for each row of the table.
#[inline(always)]
fn changes(season: &Season, at: &Geodetic, hour_angle: f64, x: &Indices) -> Row {
    let Season { a, waves: [year, half, year_odd, half_odd], .. } = season;
    // Legendre functions
    let (c, s) = sin_cos(at.latitude);
    let (c2, s2) = (c * c, s * s);
    let c4 = c2 * c2;
    let p10 = c;
    let p20 = 1.5 * c2 - 0.5;
    let p30 = c * (2.5 * c2 - 1.5);
    let p40 = 4.375 * c4 - 3.75 * c2 + 0.375;
    let p50 = c * (7.875 * c4 - 8.75 * c2 + 1.875);
    let p60 = (5.5 * c * p50 - 2.5 * p40) / 3.0;
    let p11 = s;
    let p21 = 3.0 * c * s;
    let p31 = s * (7.5 * c2 - 1.5);
    let p41 = c * s * (17.5 * c2 - 7.5);
    let p51 = s * (39.375 * c4 - 26.25 * c2 + 1.875);
    let p22 = 3.0 * s2;
    let p32 = 15.0 * c * s2;
    let p42 = s2 * (52.5 * c2 - 7.5);
    let p52 = 3.0 * c * p42 - 2.0 * p32;
    let p62 = 2.75 * c * p52 - 1.75 * p42;
    let p33 = 15.0 * s * s2;
    // the same about the magnetic pole
    let m = s * 0.19081 * cos(at.longitude - -1.2392) + c * 0.98163;
    let m2 = m * m;
    let m20 = 1.5 * m2 - 0.5;
    let m40 = 4.375 * (m2 * m2) - 3.75 * m2 + 0.375;
    let (sin_lon, cos_lon) = sin_cos(at.longitude);
    let (sh, ch) = sin_cos(hour_angle);
    let (c2h, s2h) = (ch * ch - sh * sh, 2.0 * ch * sh);
    let (c3h, s3h) = (c2h * ch - s2h * sh, s2h * ch + c2h * sh);

    #[inline(always)]
    fn add(sum: &mut Row, a: &Row, v: f64) { for (s, a) in sum.iter_mut().zip(a) { *s += a * v; } }
    /// Adds a term with a yearly wave.
    #[inline(always)]
    fn wave(sum: &mut Row, a: &Row, v: f64, w: &Row) { for ((s, a), w) in sum.iter_mut().zip(a).zip(w) { *s += a * (v * w); } }
    macro_rules! sum { ($to:ident: $($k:literal $v:expr),*) => { $( add(&mut $to, &a[$k], $v); )* } }

    // flux and magnetic activity
    let (f, b) = (x.flux - x.mean_flux, x.mean_flux - 150.0);
    let (k, l) = (x.kp3, x.kp24);
    let (kk, ll) = (k * k, l * l);
    let mut even = [0.0; 9];
    sum!(even: 4 f, 5 f * f, 6 b, 69 b * b, 82 f * p10, 83 f * p20, 84 f * p30, 85 b * p20, 86 b * p30, 87 b * p40);
    let factor: Row = std::array::from_fn(|i| 1.0 + even[i] * COUPLED[i]);
    sum!(even: 2 p20, 3 p40, 74 p10, 77 p30, 7 k, 8 m20 * k, 60 kk, 61 m20 * kk, 68 m40 * k, 64 l, 65 m20 * l, 66 ll, 72 m40 * l, 73 m20 * ll,
        75 kk * kk, 76 ll * ll, 78 p50, 79 p60);

    // seasons, and waves over the day
    let mut periodic = [0.0; 9];
    let p = &mut periodic;
    wave(p, &a[9], 1.0, year);
    wave(p, &a[10], p20, year);
    wave(p, &a[12], 1.0, half);
    wave(p, &a[13], p20, half);
    for (k, v) in [(15, p10), (16, p30), (17, p50)] { wave(p, &a[k], v, year_odd); }
    wave(p, &a[19], p10, half_odd);
    sum!(periodic: 21 p11 * ch, 22 p31 * ch, 23 p51 * ch);
    wave(&mut periodic, &a[24], p11 * ch, year_odd);
    wave(&mut periodic, &a[25], p21 * ch, year_odd);
    sum!(periodic: 26 p11 * sh, 27 p31 * sh, 28 p51 * sh);
    wave(&mut periodic, &a[29], p11 * sh, year_odd);
    wave(&mut periodic, &a[30], p21 * sh, year_odd);
    sum!(periodic: 31 p22 * c2h);
    wave(&mut periodic, &a[32], p32 * c2h, year_odd);
    sum!(periodic: 33 p22 * s2h);
    wave(&mut periodic, &a[34], p32 * s2h, year_odd);
    sum!(periodic: 35 p33 * c3h, 36 p33 * s3h, 37 p42 * c2h, 38 p42 * s2h);
    wave(&mut periodic, &a[39], p30, half_odd);
    wave(&mut periodic, &a[59], p50, half_odd);
    sum!(periodic: 88 p32 * c2h, 89 p32 * s2h, 90 p52 * c2h, 91 p52 * s2h, 92 p62 * c2h, 93 p62 * s2h);

    // magnetic activity with the season and over the day
    let mut magnetic = [0.0; 9];
    for (n, v) in [(40, p10), (41, p30), (42, p50)] {
        for i in 0..9 { magnetic[i] += a[n][i] * (v * year_odd[i] * k); }
    }
    sum!(magnetic: 43 p11 * ch * k, 44 p31 * ch * k, 45 p51 * ch * k, 46 p11 * sh * k, 47 p31 * sh * k, 48 p51 * sh * k);
    let mut longitude = [0.0; 9];
    sum!(longitude: 49 p11 * cos_lon, 50 p21 * cos_lon, 51 p31 * cos_lon, 52 p41 * cos_lon, 53 p51 * cos_lon,
        54 p11 * sin_lon, 55 p21 * sin_lon, 56 p31 * sin_lon, 57 p41 * sin_lon, 58 p51 * sin_lon);
    std::array::from_fn(|i| even[i] + (periodic[i] + magnetic[i] + longitude[i]) * factor[i])
}
