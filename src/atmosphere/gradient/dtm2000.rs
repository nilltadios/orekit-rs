//! DTM2000 with derivatives; see the version without.
use super::none;
use crate::atmosphere::dtm2000::{Indices, Row, Season, COUPLED, GASES};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::Gradient;

/// Density at a latitude, longitude and altitude with a local hour angle (0 at midnight); NaN below 120 km.
pub(super) fn density<const N: usize>(season: &Season, [latitude, longitude, altitude]: [Gradient<N>; 3], hour_angle: Gradient<N>, indices: &Indices) -> Gradient<N> {
    if !(altitude.v >= 120000.0) { return none(); }
    const RADIUS: f64 = 6356.77;
    const BASE: f64 = 120.0;
    let km = altitude / 1000.0;
    let g = changes(season, latitude, longitude, hour_angle, indices);
    let first = &season.a[1];
    let top = (g[0] + 1.0) * first[0];
    let t120 = g[7] + first[7];
    let sigma = (g[8] + first[8]) / (top - t120);
    let height = sigma * ((km - BASE) * ((km + RADIUS).inverse() * (BASE + RADIUS)));
    let t = top - (top - t120) * (-height).exp();
    let ratio = 1.0 + BASE / RADIUS;
    let scale = (sigma * 831.4 * top).inverse() * (980.665 / (ratio * ratio));
    let cooling = (t120 / t).log();
    let mut rho = Gradient::ZERO;
    for (i, (diffusion, mass, molecule)) in GASES.into_iter().enumerate() {
        let gamma = scale * mass;
        let gas = g[i + 1].exp() * first[i + 1];
        rho = rho + gas * (cooling * (gamma + (1.0 + diffusion)) - height * gamma).exp() * molecule;
    }
    rho * 1000.0
}

/// Sums for each row of the table.
struct Sums<'a, const N: usize> { a: &'a [Row; 97], rows: [Gradient<N>; 9] }

impl<const N: usize> Sums<'_, N> {
    /// Adds term number `k`.
    #[inline(always)]
    fn add(&mut self, k: usize, v: Gradient<N>) { for (s, &a) in self.rows.iter_mut().zip(&self.a[k]) { *s = *s + v * a; } }
    /// Adds one with a wave over the year.
    #[inline(always)]
    fn wave(&mut self, k: usize, v: Gradient<N>, wave: &Row) { for ((s, &a), &w) in self.rows.iter_mut().zip(&self.a[k]).zip(wave) { *s = *s + v * w * a; } }
}

/// The function G of the model for each row of the table.
fn changes<const N: usize>(season: &Season, latitude: Gradient<N>, longitude: Gradient<N>, hour_angle: Gradient<N>, x: &Indices) -> [Gradient<N>; 9] {
    let Season { a, waves: [year, half, year_odd, half_odd], .. } = season;
    // Legendre functions
    let (c, s) = latitude.sin_cos();
    let (c2, s2) = (c.square(), s * s);
    let c4 = c2.square();
    let p10 = c;
    let p20 = c2 * 1.5 - 0.5;
    let p30 = c * (c2 * 2.5 - 1.5);
    let p40 = c4 * 4.375 - c2 * 3.75 + 0.375;
    let p50 = c * (c4 * 7.875 - c2 * 8.75 + 1.875);
    let p60 = (c * 5.5 * p50 - p40 * 2.5) / 3.0;
    let p11 = s;
    let p21 = c * 3.0 * s;
    let p31 = s * (c2 * 7.5 - 1.5);
    let p41 = c * s * (c2 * 17.5 - 7.5);
    let p51 = s * (c4 * 39.375 - c2 * 26.25 + 1.875);
    let p22 = s2 * 3.0;
    let p32 = c * 15.0 * s2;
    let p42 = s2 * (c2 * 52.5 - 7.5);
    let p52 = c * 3.0 * p42 - p32 * 2.0;
    let p62 = c * 2.75 * p52 - p42 * 1.75;
    let p33 = s * 15.0 * s2;
    // the same about the magnetic pole
    let m = s * 0.19081 * (longitude - -1.2392).cos() + c * 0.98163;
    let m2 = m * m;
    let m20 = m2 * 1.5 - 0.5;
    let m40 = m2 * m2 * 4.375 - m2 * 3.75 + 0.375;
    let (sin_lon, cos_lon) = longitude.sin_cos();
    let (sh, ch) = hour_angle.sin_cos();
    let (c2h, s2h) = (ch * ch - sh * sh, ch * sh * 2.0);
    let (c3h, s3h) = (c2h * ch - s2h * sh, s2h * ch + c2h * sh);
    let one = Gradient::ONE;

    // flux and magnetic activity
    let (f, b) = (x.flux - x.mean_flux, x.mean_flux - 150.0);
    let (k, l) = (x.kp3, x.kp24);
    let (kk, ll) = (k * k, l * l);
    let mut even = Sums { a, rows: [Gradient::ZERO; 9] };
    for (k, v) in [(4, one * f), (5, one * (f * f)), (6, one * b), (69, one * (b * b)), (82, p10 * f), (83, p20 * f), (84, p30 * f),
        (85, p20 * b), (86, p30 * b), (87, p40 * b)] { even.add(k, v); }
    let factor: [Gradient<N>; 9] = std::array::from_fn(|i| even.rows[i] * COUPLED[i] + 1.0);
    for (k, v) in [(2, p20), (3, p40), (7, one * k), (8, m20 * k), (60, one * kk), (61, m20 * kk), (68, m40 * k), (64, one * l), (65, m20 * l),
        (66, one * ll), (72, m40 * l), (73, m20 * ll), (74, p10), (75, one * (kk * kk)), (76, one * (ll * ll)), (77, p30), (78, p50), (79, p60)] { even.add(k, v); }

    // seasons, and waves over the day
    let mut sums = Sums { a, rows: [Gradient::ZERO; 9] };
    for (k, v, w) in [(9, one, year), (10, p20, year), (12, one, half), (13, p20, half), (15, p10, year_odd), (16, p30, year_odd), (17, p50, year_odd), (19, p10, half_odd)] {
        sums.wave(k, v, w);
    }
    for (first, t) in [(21, ch), (26, sh)] {
        let v = p11 * t;
        for (k, v) in [(first, v), (first + 1, p31 * t), (first + 2, p51 * t)] { sums.add(k, v); }
        sums.wave(first + 3, v, year_odd);
        sums.wave(first + 4, p21 * t, year_odd);
    }
    for (first, t) in [(31, c2h), (33, s2h)] {
        sums.add(first, p22 * t);
        sums.wave(first + 1, p32 * t, year_odd);
    }
    for (k, v) in [(35, p33 * c3h), (36, p33 * s3h), (37, p42 * c2h), (38, p42 * s2h)] { sums.add(k, v); }
    sums.wave(39, p30, half_odd);
    sums.wave(59, p50, half_odd);
    for (k, v) in [(88, p32 * c2h), (89, p32 * s2h), (90, p52 * c2h), (91, p52 * s2h), (92, p62 * c2h), (93, p62 * s2h)] { sums.add(k, v); }

    // magnetic activity with the season and over the day
    for (n, v) in [(40, p10), (41, p30), (42, p50)] { for i in 0..9 { sums.rows[i] = sums.rows[i] + v * year_odd[i] * k * a[n][i]; } }
    for (n, v) in [(43, p11 * ch), (44, p31 * ch), (45, p51 * ch), (46, p11 * sh), (47, p31 * sh), (48, p51 * sh)] { sums.add(n, v * k); }
    for (first, t) in [(49, cos_lon), (54, sin_lon)] { for (k, p) in [p11, p21, p31, p41, p51].into_iter().enumerate() { sums.add(first + k, p * t); } }
    std::array::from_fn(|i| even.rows[i] + sums.rows[i] * factor[i])
}
