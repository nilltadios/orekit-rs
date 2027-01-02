//! NRLMSISE-00 total mass density (Picone, Hedin, Drob and Aikin, 2002), usually with all variations switched on and the daily
//! magnetic index. Unlike the reference, temperatures and spline integrals are computed once per height, not per gas.
use super::tables::*;
use super::weather::Activity;
use crate::bodies::Ephemeris;
use crate::math::fast::{cos, exp, log, min, pow, sin, sin_cos};
use crate::math::lanes::Lanes;
use crate::math::scalar::Scalar;
use crate::math::vector::linear_combination;
use crate::time::{Date, Epoch};
use std::array::from_fn;

pub(super) const DEG: f64 = 1.74533e-2;
pub(super) const DAY: f64 = 1.72142e-2;
pub(super) const HOUR: f64 = 0.2618;
pub(super) const SEC: f64 = 7.2722e-5;
pub(super) const AMU: f64 = 1.66e-27;
pub(super) const R_GAS: f64 = 831.4;
pub(super) const FLUX_REF: f64 = 150.0;
pub(super) const MIN_TEMP: f64 = 50.0;
/// Heights (km) of the temperature nodes, from 123 km to the ground.
pub(super) const ZN1: [f64; 5] = [123.435, 110.0, 100.0, 90.0, 72.5];
pub(super) const ZN2: [f64; 4] = [72.5, 55.0, 45.0, 32.5];
pub(super) const ZN3: [f64; 5] = [32.5, 20.0, 15.0, 10.0, 0.0];
pub(super) const ZMIX: f64 = 62.5;
/// Lower boundary of the diffusive part (km).
pub(super) const ZLB: f64 = 120.0;
pub(super) const MASS: [f64; 7] = [4.0, 16.0, 28.0, 32.0, 40.0, 1.0, 14.0];

/// Where and when, in the units of the model.
#[derive(Clone, Copy, Debug)]
pub struct Place { pub day_of_year: i32, /// Seconds in the day.
    pub sec: f64, /// Degrees.
    pub latitude: f64, pub longitude: f64, /// Hours.
    pub solar_time: f64, /// Kilometres.
    pub altitude: f64 }

/// Which variations count, and how the solar time is found (`NRLMSISE00.withSwitch`, `withLocalSolarTimeMode`).
#[derive(Clone, Copy)]
pub struct Settings<'a> {
    /// By their numbers from 1 to 23 as in Orekit: whether a variation is there itself, and in those of others. Number 9 is -1 for the magnetic activity of the last days.
    main: [f64; 24], cross: [f64; 24],
    /// Take the hour angle of the Sun instead of the mean time at the longitude.
    pub sun: Option<&'a Ephemeris>,
}

impl Settings<'_> {
    pub const USUAL: Self = Self { main: [1.0; 24], cross: [1.0; 24], sun: None };

    /// With 1, a variation counts; with 0, it does not; with 2 only in others. For number 9 also -1, and -2 if it only counts in others. `None` for an unknown number.
    pub fn with_switch(mut self, number: usize, value: i32) -> Option<Self> {
        if !(1..=23).contains(&number) { return None; }
        let (main, cross) = if number == 9 { (value.abs() == 1, matches!(value.abs(), 1 | 2)) } else { (value == 1, value > 0) };
        self.main[number] = if main { value as f64 } else { 0.0 };
        self.cross[number] = if cross { 1.0 } else { 0.0 };
        Some(self)
    }

    /// Whether the indices of the last days count instead of the daily one.
    pub(crate) fn by_history(&self) -> bool { self.main[9] < 0.0 }

    /// The factor of a variation. Where all are usual, nothing is looked up.
    #[inline(always)] pub(super) fn of<const USUAL: bool>(&self, i: usize) -> f64 { if USUAL { 1.0 } else { self.main[i].abs() } }
    #[inline(always)] pub(super) fn in_others<const USUAL: bool>(&self, i: usize) -> f64 { if USUAL { 1.0 } else { self.cross[i] } }
}

/// A variation times its switch. Orekit does not compute one that is off, which matters where the activity makes it infinite.
#[inline(always)]
pub(super) fn if_on<const USUAL: bool, T: Scalar>(t: T, switch: f64) -> T { if !USUAL && switch == 0.0 { T::ZERO } else { t * switch } }

/// The magnetic activity of the last days (Eq. A24a and A24d): what the index of three hours says, and how the others fade.
pub(super) fn faded(ap: f64, p24: f64, p25: f64) -> f64 { let am4 = ap - 4.0; am4 + (p25 - 1.0) * (am4 + (exp(-p24 * am4) - 1.0) / p24) }

/// What only changes with the day, kept from one call to the next: midnight and the seasonal terms of every set.
#[derive(Default)]
pub struct Seasons { pub(super) midnight: Option<(Date, Epoch)>, pub(super) dtm2000: Option<super::dtm2000::Season>, day: i32, pub(super) wide: Vec<[f64; 4]>, pub(super) narrow: Vec<[f64; 8]> }

/// The 11 sets for `globe`: exospheric temperature, gradient, then densities; and the 14 for `region`.
pub(super) fn wide(i: usize) -> &'static [f64; 150] { match i { 0 => &PT, 1 => &PS, _ => &PD[i - 2] } }
pub(super) fn narrow(i: usize) -> &'static [f64; 100] { if i < 4 { &PTL[i] } else { &PMA[i - 4] } }

impl Seasons {
    pub(super) fn update(&mut self, day: i32) {
        if self.day == day && !self.wide.is_empty() { return; }
        self.day = day;
        let doy = day as f64;
        let year = |p: f64| cos(DAY * (doy - p));
        let half = |p: f64| cos(2.0 * DAY * (doy - p));
        self.wide = (0..11).map(wide).map(|p| [year(p[31]), half(p[17]), year(p[13]), half(p[38])]).collect();
        self.narrow = (0..14).map(narrow).map(|p| [year(p[31]), half(p[17]), year(p[13]), half(p[38]), year(p[81]), half(p[86]), year(p[84]), half(p[88])]).collect();
    }
}

struct Model<'a, const USUAL: bool> {
    at: &'a Place, activity: &'a Activity, settings: &'a Settings<'a>, history: &'a [f64; 7], seasons: &'a Seasons,
    /// Gravity at the surface and effective Earth radius at this latitude.
    g_lat: f64, r_lat: f64,
    /// Legendre polynomials by order and degree.
    plg: [[f64; 8]; 4],
    /// (sin, cos) of one, two and three times the solar time angle, and of the longitude.
    tide: [(f64, f64); 3], lon: (f64, f64),
    waves: Waves,
    /// Magnetic activity term of the last set used by `globe`.
    magnetic: f64,
}

/// Temperatures between 72.5 and 123 km for given exospheric values.
struct Profile { t_inf: f64, t_lb: f64, s: f64, top: f64, spline: Spline<5>, span: f64 }

/// Temperature and height integrals at one height.
struct Level { below: bool, zg2: f64, tt: f64, tz: f64, integral: f64 }

struct Spline<const N: usize> { x: [f64; N], y: [f64; N], y2: [f64; N] }

impl<const N: usize> Spline<N> {
    fn new(x: [f64; N], y: [f64; N], first: f64, last: f64) -> Self {
        let (mut y2, mut u) = ([0.0; N], [0.0; N]);
        if first < 1e30 {
            y2[0] = -0.5;
            u[0] = (3.0 / (x[1] - x[0])) * ((y[1] - y[0]) / (x[1] - x[0]) - first);
        }
        for i in 1..N - 1 {
            let sig = (x[i] - x[i - 1]) / (x[i + 1] - x[i - 1]);
            let p = sig * y2[i - 1] + 2.0;
            y2[i] = (sig - 1.0) / p;
            u[i] = (6.0 * ((y[i + 1] - y[i]) / (x[i + 1] - x[i]) - (y[i] - y[i - 1]) / (x[i] - x[i - 1])) / (x[i + 1] - x[i - 1]) - sig * u[i - 1]) / p;
        }
        let (mut qn, mut un) = (0.0, 0.0);
        if last < 1e30 {
            qn = 0.5;
            un = (3.0 / (x[N - 1] - x[N - 2])) * (last - (y[N - 1] - y[N - 2]) / (x[N - 1] - x[N - 2]));
        }
        y2[N - 1] = (un - qn * u[N - 2]) / (qn * y2[N - 2] + 1.0);
        for k in (0..N - 1).rev() { y2[k] = y2[k] * y2[k + 1] + u[k]; }
        Self { x, y, y2 }
    }

    fn at(&self, x: f64) -> f64 {
        let (mut lo, mut hi) = (0, N - 1);
        while hi - lo > 1 {
            let k = (hi + lo) / 2;
            if self.x[k] > x { hi = k } else { lo = k }
        }
        let h = self.x[hi] - self.x[lo];
        let (a, b) = ((self.x[hi] - x) / h, (x - self.x[lo]) / h);
        a * self.y[lo] + b * self.y[hi] + ((a * a * a - a) * self.y2[lo] + (b * b * b - b) * self.y2[hi]) * h * h / 6.0
    }

    /// Integral from the first node to `x`.
    fn integral(&self, x: f64) -> f64 {
        let mut sum = 0.0;
        for hi in 1..N {
            let lo = hi - 1;
            if x <= self.x[lo] { break; }
            let xx = if hi < N - 1 && x >= self.x[hi] { self.x[hi] } else { x };
            let h = self.x[hi] - self.x[lo];
            let (a, b) = ((self.x[hi] - xx) / h, (xx - self.x[lo]) / h);
            let (a2, b2) = (a * a, b * b);
            sum += ((1.0 - a2) * self.y[lo] / 2.0 + b2 * self.y[hi] / 2.0
                + ((-(1.0 + a2 * a2) / 4.0 + a2 / 2.0) * self.y2[lo] + (b2 * b2 / 4.0 - b2 / 2.0) * self.y2[hi]) * h * h / 6.0) * h;
        }
        sum
    }
}

/// Correction for chemistry and dissociation.
fn correction(alt: f64, r: f64, h: f64, zh: f64) -> f64 {
    let e = (alt - zh) / h;
    if e > 70.0 { 1.0 } else if e < -70.0 { exp(r) } else { exp(r / (1.0 + exp(e))) }
}

/// The same with two scale heights.
fn correction2(alt: f64, r: f64, h1: f64, zh: f64, h2: f64) -> f64 {
    let (e1, e2) = ((alt - zh) / h1, (alt - zh) / h2);
    if e1 > 70.0 || e2 > 70.0 { 1.0 } else if e1 < -70.0 && e2 < -70.0 { exp(r) } else { exp(r / (1.0 + 0.5 * (exp(e1) + exp(e2)))) }
}

/// Joins the diffusive density `dd` and the mixed density `dm` at the turbopause.
fn join(dd: f64, dm: f64, zhm: f64, xmm: f64, xm: f64) -> f64 {
    if !(dm > 0.0 && dd > 0.0) {
        if dm == 0.0 { return if dd == 0.0 { 1.0 } else { dd }; }
        if dd == 0.0 { return dm; }
    }
    let a = zhm / (xmm - xm);
    let y = a * log(dm / dd);
    if y < -10.0 { dd } else if y > 10.0 { dm } else { dd * pow(1.0 + exp(y), 1.0 / a) }
}

/// Cosines of the daily waves of every set for `globe`, in the order in which it uses them.
type Waves = [[f64; 6]; 11];

#[inline(always)]
fn waves(at: &Place) -> Waves {
    let mut out: Waves = from_fn(|i| {
        let p = wide(i);
        [HOUR * (at.solar_time - p[124]), SEC * (at.sec - p[71]), SEC * (at.sec - p[79]) + 2.0 * (DEG * at.longitude),
            DEG * (at.longitude - p[63]), DEG * (at.longitude - p[118]), SEC * (at.sec - p[75])]
    });
    // 66 is not a multiple of 4: the scalar cosine gives the same bits for the rest
    let (groups, rest) = out.as_flattened_mut().as_chunks_mut::<4>();
    for g in groups { *g = Lanes(*g).sin_cos().1.0; }
    for x in rest { *x = cos(*x); }
    out
}

fn waves_best(at: &Place) -> Waves {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        #[target_feature(enable = "avx2")]
        fn avx2(at: &Place) -> Waves { waves(at) }
        // SAFETY: AVX2 was detected
        return unsafe { avx2(at) };
    }
    waves(at)
}

impl<'a, const USUAL: bool> Model<'a, USUAL> {
    fn new(at: &'a Place, activity: &'a Activity, settings: &'a Settings<'a>, history: &'a [f64; 7], seasons: &'a Seasons) -> Self {
        let c2 = cos(2.0 * DEG * if settings.of::<USUAL>(2) == 0.0 { 45.0 } else { at.latitude });
        let g_lat = 980.616 * (1.0 - 0.0026373 * c2);
        let r_lat = 2.0 * g_lat / (3.085462e-6 + 2.27e-9 * c2) * 1.0e-5;
        let (c, s) = sin_cos(DEG * at.latitude);
        let mut p = [[0.0; 8]; 4];
        p[0][1] = c;
        p[0][2] = (3.0 * c * p[0][1] - 1.0) / 2.0;
        p[0][3] = (5.0 * c * p[0][2] - 2.0 * p[0][1]) / 3.0;
        p[0][4] = (7.0 * c * p[0][3] - 3.0 * p[0][2]) / 4.0;
        p[0][5] = (9.0 * c * p[0][4] - 4.0 * p[0][3]) / 5.0;
        p[0][6] = (11.0 * c * p[0][5] - 5.0 * p[0][4]) / 6.0;
        p[1][1] = s;
        p[1][2] = 3.0 * c * p[1][1];
        p[1][3] = (5.0 * c * p[1][2] - 3.0 * p[1][1]) / 2.0;
        p[1][4] = (7.0 * c * p[1][3] - 4.0 * p[1][2]) / 3.0;
        p[1][5] = (9.0 * c * p[1][4] - 5.0 * p[1][3]) / 4.0;
        p[1][6] = (11.0 * c * p[1][5] - 6.0 * p[1][4]) / 5.0;
        p[2][2] = 3.0 * s * p[1][1];
        p[2][3] = 5.0 * c * p[2][2];
        p[2][4] = (7.0 * c * p[2][3] - 5.0 * p[2][2]) / 2.0;
        p[2][5] = (9.0 * c * p[2][4] - 6.0 * p[2][3]) / 3.0;
        p[2][6] = (11.0 * c * p[2][5] - 7.0 * p[2][4]) / 4.0;
        p[2][7] = (13.0 * c * p[2][6] - 8.0 * p[2][5]) / 5.0;
        p[3][3] = 5.0 * s * p[2][2];
        p[3][4] = 7.0 * c * p[3][3];
        p[3][5] = (9.0 * c * p[3][4] - 7.0 * p[3][3]) / 2.0;
        p[3][6] = (11.0 * c * p[3][5] - 8.0 * p[3][4]) / 3.0;
        let add = |a: (f64, f64), b: (f64, f64)| (linear_combination([a.0, a.1], [b.1, b.0]), linear_combination([a.1, -a.0], [b.1, b.0]));
        let one = sin_cos(HOUR * at.solar_time);
        let two = add(one, one);
        Self { at, activity, settings, history, seasons, g_lat, r_lat, plg: p, tide: [one, two, add(one, two)], lon: sin_cos(DEG * at.longitude), waves: waves_best(at), magnetic: 0.0 }
    }

    /// Global variation of set `i` with place, season, solar time and activity.
    fn globe(&mut self, i: usize) -> f64 {
        let (p, l) = (wide(i), &self.plg);
        let [cd32, cd18, cd14, cd39] = self.seasons.wide[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let w = &self.waves[i];
        let (on, cross) = (|i| self.settings.of::<USUAL>(i), |i| self.settings.in_others::<USUAL>(i));
        let daily = cd14 * cross(5);
        let df = self.activity.flux - self.activity.mean_flux;
        let dfa = self.activity.mean_flux - FLUX_REF;
        let t0 = p[19] * df * (1.0 + p[59] * dfa) + p[20] * df * df + p[21] * dfa + p[29] * dfa * dfa;
        let f1 = 1.0 + (p[47] * dfa + p[19] * df + p[20] * df * df) * cross(1);
        let f2 = 1.0 + (p[49] * dfa + p[19] * df + p[20] * df * df) * cross(1);
        let t1 = (p[1] * l[0][2] + p[2] * l[0][4] + p[22] * l[0][6]) + (p[14] * l[0][2]) * dfa * cross(1) + p[26] * l[0][1];
        let t2 = p[18] * cd32;
        let t3 = (p[15] + p[16] * l[0][2]) * cd18;
        let t4 = f1 * (p[9] * l[0][1] + p[10] * l[0][3]) * cd14;
        let t5 = p[37] * l[0][1] * cd39;
        let t71 = (p[11] * l[1][2]) * daily;
        let t72 = (p[12] * l[1][2]) * daily;
        let t6 = f2 * ((p[3] * l[1][1] + p[4] * l[1][3] + p[27] * l[1][5] + t71) * c1 + (p[6] * l[1][1] + p[7] * l[1][3] + p[28] * l[1][5] + t72) * s1);
        let t81 = (p[23] * l[2][3] + p[35] * l[2][5]) * daily;
        let t82 = (p[33] * l[2][3] + p[36] * l[2][5]) * daily;
        let t7 = f2 * ((p[5] * l[2][2] + p[41] * l[2][4] + t81) * c2 + (p[8] * l[2][2] + p[42] * l[2][4] + t82) * s2);
        let t13 = f2 * ((p[39] * l[3][3] + (p[93] * l[3][4] + p[46] * l[3][6]) * daily) * s3 + (p[40] * l[3][3] + (p[94] * l[3][4] + p[48] * l[3][6]) * daily) * c3);
        let apd = self.activity.ap - 4.0;
        let p44 = if p[43] < 0.0 { 1.0e-5 } else { p[43] };
        let ap = apd + (p[44] - 1.0) * (apd + (exp(-p44 * apd) - 1.0) / p44);
        let t8 = ap * (p[32] + p[45] * l[0][2] + p[34] * l[0][4] + (p[100] * l[0][1] + p[101] * l[0][3] + p[102] * l[0][5]) * daily
            + (p[121] * l[1][1] + p[122] * l[1][3] + p[123] * l[1][5]) * cross(7) * w[0]);
        let (sl, cl) = self.lon;
        let t10 = (1.0 + p[80] * dfa * cross(1)) * ((p[64] * l[1][2] + p[65] * l[1][4] + p[66] * l[1][6] + p[103] * l[1][1] + p[104] * l[1][3] + p[105] * l[1][5]
            + (p[109] * l[1][1] + p[110] * l[1][3] + p[111] * l[1][5]) * daily) * cl
            + (p[90] * l[1][2] + p[91] * l[1][4] + p[92] * l[1][6] + p[106] * l[1][1] + p[107] * l[1][3] + p[108] * l[1][5]
            + (p[112] * l[1][1] + p[113] * l[1][3] + p[114] * l[1][5]) * daily) * sl);
        let mut t11 = ((1.0 + p[95] * l[0][1]) * (1.0 + p[81] * dfa * cross(1)) * (1.0 + p[119] * l[0][1] * cross(5) * cd14)
            * (p[68] * l[0][1] + p[69] * l[0][3] + p[70] * l[0][5])) * w[1];
        t11 += (cross(11) * (1.0 + p[137] * dfa * cross(1)) * (p[76] * l[2][3] + p[77] * l[2][5] + p[78] * l[2][7])) * w[2];
        let t12 = ap * cross(11) * (1.0 + p[120] * l[0][1]) * ((p[60] * l[1][2] + p[61] * l[1][4] + p[62] * l[1][6]) * w[3])
            + (ap * cross(11) * daily * (p[115] * l[1][1] + p[116] * l[1][3] + p[117] * l[1][5])) * w[4]
            + (ap * cross(12) * (p[83] * l[0][1] + p[84] * l[0][3] + p[85] * l[0][5])) * w[5];
        let (magnetic, t8, t12) = if USUAL || !self.settings.by_history() { (ap, t8, t12) } else { self.by_history(p, daily, cross(7), [cross(11), cross(12)]) };
        let (east, if_on) = (on(10), if_on::<USUAL, f64>);
        let all = [t0 * on(1), t1 * on(2), t2 * on(3), t3 * on(4), t4 * on(5), t5 * on(6), if_on(t6, on(7)), if_on(t7, on(8)), if_on(t8, on(9)), if_on(t10, east * on(11)), if_on(t11, east * on(12)), if_on(t12, east * on(13)), if_on(t13, on(14))];
        self.magnetic = magnetic;
        all.iter().fold(p[30], |sum, t| sum + t)
    }

    /// The magnetic activity of the last days, and what it changes in `globe`.
    fn by_history(&self, p: &[f64; 150], daily: f64, diurnal: f64, [longitude, time]: [f64; 2]) -> (f64, f64, f64) {
        if p[51] == 0.0 { return (self.magnetic, 0.0, 0.0); }
        let (at, l) = (self.at, &self.plg);
        let ex = min(exp(-10800.0 * p[51].abs() / (1.0 + p[138] * (45.0 - at.latitude.abs()))), 0.99999);
        let [_, g1, g2, g3, g4, g5, g6] = self.history.map(|ap| faded(ap, p[24].max(1.0e-4), p[25]));
        let ex2 = ex * ex;
        let (ex3, ex4) = (ex * ex2, ex2 * ex2);
        let ex8 = ex4 * ex4;
        let ex12 = ex4 * ex8;
        let later = g2 * ex + g3 * ex2 + g4 * ex3;
        let days = g5 * ex4 + g6 * ex12;
        let rest = 1.0 - ex;
        let sum = 1.0 + (1.0 - ex3 * ex4 * ex12) / rest * ex.sqrt();
        let ap = (g1 + (later + days * (1.0 - ex8) / rest)) / sum;
        let t8 = ap * (p[50] + p[96] * l[0][2] + p[54] * l[0][4] + (p[125] * l[0][1] + p[126] * l[0][3] + p[127] * l[0][5]) * daily
            + (p[128] * l[1][1] + p[129] * l[1][3] + p[130] * l[1][5]) * diurnal * cos(HOUR * (at.solar_time - p[131])));
        let t12 = ap * longitude * (1.0 + p[132] * l[0][1]) * (p[52] * l[1][2] + p[98] * l[1][4] + p[67] * l[1][6]) * cos(DEG * (at.longitude - p[97]))
            + ap * longitude * daily * (p[133] * l[1][1] + p[134] * l[1][3] + p[135] * l[1][5]) * cos(DEG * (at.longitude - p[136]))
            + ap * time * (p[55] * l[0][1] + p[56] * l[0][3] + p[57] * l[0][5]) * cos(SEC * (at.sec - p[58]));
        (ap, t8, t12)
    }

    /// The same for the coefficient sets of the lower atmosphere.
    fn region(&self, i: usize) -> f64 {
        let (p, l) = (narrow(i), &self.plg);
        let [cd32, cd18, cd14, cd39, a, b, c, d] = self.seasons.narrow[i];
        let [(s1, c1), (s2, c2), (s3, c3)] = self.tide;
        let (on, cross) = (|i| self.settings.of::<USUAL>(i), |i| self.settings.in_others::<USUAL>(i));
        let daily = cd14 * cross(5);
        let t0 = p[21] * (self.activity.mean_flux - FLUX_REF);
        let t1 = p[1] * l[0][2] + p[2] * l[0][4] + p[22] * l[0][6] + p[26] * l[0][1] + p[14] * l[0][3] + p[59] * l[0][5];
        let t2 = (p[18] + p[47] * l[0][2] + p[29] * l[0][4]) * cd32;
        let t3 = (p[15] + p[16] * l[0][2] + p[30] * l[0][4]) * cd18;
        let t4 = (p[9] * l[0][1] + p[10] * l[0][3] + p[20] * l[0][5]) * cd14;
        let t5 = (p[37] * l[0][1]) * cd39;
        let t71 = p[11] * l[1][2] * daily;
        let t72 = p[12] * l[1][2] * daily;
        let t6 = (p[3] * l[1][1] + p[4] * l[1][3] + t71) * c1 + (p[6] * l[1][1] + p[7] * l[1][3] + t72) * s1;
        let t81 = (p[23] * l[2][3] + p[35] * l[2][5]) * daily;
        let t82 = (p[33] * l[2][3] + p[36] * l[2][5]) * daily;
        let t7 = (p[5] * l[2][2] + p[41] * l[2][4] + t81) * c2 + (p[8] * l[2][2] + p[42] * l[2][4] + t82) * s2;
        let t13 = p[39] * l[3][3] * s3 + p[40] * l[3][3] * c3;
        let t8 = if USUAL || !self.settings.by_history() { self.magnetic * (p[32] + p[45] * l[0][2] * cross(2)) } else { self.magnetic * (p[50] + p[96] * l[0][2] * cross(2)) };
        let ((sl, cl), if_on) = (self.lon, if_on::<USUAL, f64>);
        let t10 = (1.0 + l[0][1] * (p[80] * cross(5) * a + p[85] * cross(6) * b) + p[83] * cross(3) * c + p[87] * cross(4) * d)
            * ((p[64] * l[1][2] + p[65] * l[1][4] + p[66] * l[1][6] + p[74] * l[1][1] + p[75] * l[1][3] + p[76] * l[1][5]) * cl
            + (p[90] * l[1][2] + p[91] * l[1][4] + p[92] * l[1][6] + p[77] * l[1][1] + p[78] * l[1][3] + p[79] * l[1][5]) * sl);
        [t0 * on(1), t1 * on(2), t2 * on(3), t3 * on(4), t4 * on(5), t5 * on(6), if_on(t6, on(7)), if_on(t7, on(8)), if_on(t8, on(9)), if_on(t10, on(10) * on(11)), if_on(t13, on(14))].iter().fold(0.0, |sum, t| sum + t)
    }

    /// Geopotential height difference.
    fn zeta(&self, z: f64, base: f64) -> f64 { (z - base) * (self.r_lat + base) / (self.r_lat + z) }
    fn gravity(&self, alt: f64) -> f64 { let r = 1.0 + alt / self.r_lat; self.g_lat / (r * r) }

    fn profile(&self, t_inf: f64, t_lb: f64, s: f64, tn1: &[f64; 5], gradient: f64) -> Profile {
        let top = t_inf - (t_inf - t_lb) * exp(-s * self.zeta(ZN1[0], ZLB));
        let p = (self.r_lat + ZLB) / (self.r_lat + ZN1[0]);
        let top_gradient = (t_inf - top) * s * p * p;
        let (spline, span) = self.nodes(&ZN1, &[top, tn1[1], tn1[2], tn1[3], tn1[4]], top_gradient, gradient);
        Profile { t_inf, t_lb, s, top, spline, span }
    }

    /// Spline of the inverse temperature through nodes at heights `z`, and its extent in geopotential height.
    fn nodes<const N: usize>(&self, z: &[f64; N], t: &[f64; N], first: f64, last: f64) -> (Spline<N>, f64) {
        let span = self.zeta(z[N - 1], z[0]);
        let q = (self.r_lat + z[N - 1]) / (self.r_lat + z[0]);
        let d1 = -first / (t[0] * t[0]) * span;
        let d2 = -last / (t[N - 1] * t[N - 1]) * span * q * q;
        (Spline::new(z.map(|z1| self.zeta(z1, z[0]) / span), t.map(|t| 1.0 / t), d1, d2), span)
    }

    fn level(&self, alt: f64, p: &Profile) -> Level {
        let below = alt < ZN1[0];
        let zg2 = self.zeta(if alt > ZN1[0] { alt } else { ZN1[0] }, ZLB);
        let tt = if below { p.top } else { p.t_inf - (p.t_inf - p.t_lb) * exp(-p.s * zg2) };
        if !below { return Level { below, zg2, tt, tz: tt, integral: 0.0 }; }
        let x = self.zeta(if alt > ZN1[4] { alt } else { ZN1[4] }, ZN1[0]) / p.span;
        Level { below, zg2, tt, tz: 1.0 / p.spline.at(x), integral: p.spline.integral(x) }
    }

    /// Density at a level of a gas of mass `xm` whose density at the lower boundary is `base`.
    fn density(&self, l: &Level, p: &Profile, base: f64, xm: f64, alpha: f64) -> f64 {
        let gamma = xm * self.gravity(ZLB) / (R_GAS * p.s * p.t_inf);
        let e = if l.tt <= 0.0 { MIN_TEMP } else { min(MIN_TEMP, exp(-p.s * gamma * l.zg2)) };
        let mut d = base * e * pow(p.t_lb / l.tt, 1.0 + alpha + gamma);
        if !d.is_finite() {
            // the reference gives up when the exponent is at its limit
            if e >= MIN_TEMP { return f64::NAN; }
            d = base * exp(log(p.t_lb / l.tt) * (1.0 + alpha + gamma) - p.s * gamma * l.zg2);
        }
        if l.below {
            let gamma = xm * self.gravity(ZN1[0]) * p.span / R_GAS;
            let e = if l.tz <= 0.0 { MIN_TEMP } else { min(MIN_TEMP, gamma * l.integral) };
            d *= pow(p.top / l.tz, 1.0 + alpha) * exp(-e);
        }
        d
    }

    fn total(&mut self) -> f64 {
        let ground = self.at.altitude;
        let alt = if ground > ZN2[0] { ground } else { ZN2[0] };
        let xmm = PDM[2][4];
        let settings = self.settings;
        let on = |i| settings.of::<USUAL>(i);
        let mixed = on(15) != 0.0;
        let mut t_inf = PTM[0] * PT[0];
        if alt > ZN1[0] { t_inf *= 1.0 + on(16) * self.globe(0); }
        let mut g0 = PTM[3] * PS[0];
        if alt > ZN1[4] { g0 *= 1.0 + on(19) * self.globe(1); }
        let t_lb = PTM[1] * PD[3][0] * (1.0 + on(17) * self.globe(5));
        let s = g0 / (t_inf - t_lb);
        let mut tn1 = [0.0, PTM[6] * PTL[0][0], PTM[2] * PTL[1][0], PTM[7] * PTL[2][0], PTM[4] * PTL[3][0]];
        let mut gradient = PTM[8] * PMA[8][0];
        if alt < 300.0 {
            let r = PTM[4] * PTL[3][0];
            for (i, t) in tn1[1..].iter_mut().enumerate() { *t /= 1.0 - on(18) * if i < 3 { 1.0 } else { on(20) } * self.region(i); }
            gradient *= 1.0 + on(18) * on(20) * self.region(4 + 8);
            gradient *= tn1[4] * tn1[4] / (r * r);
        }
        let p = self.profile(t_inf, t_lb, s, &tn1, gradient);
        let here = self.level(alt, &p);

        // molecular nitrogen first: the other gases refer to it
        let g28 = on(21) * self.globe(4);
        let db28 = PDM[2][0] * exp(g28) * PD[2][0];
        let mut n2 = self.density(&here, &p, db28, 28.0, 0.0);
        let zhf = PDL[1][24] * (1.0 + on(5) * PDL[0][24] * sin(DEG * self.at.latitude) * cos(DAY * (self.at.day_of_year as f64 - PT[13])));
        let zhm = PDM[2][3] * PDL[1][5];
        let b28 = self.density(&self.level(PDM[2][2] * zhf, &p), &p, db28, 28.0 - xmm, -1.0);
        let mut dm28 = 0.0;
        if mixed && alt <= 160.0 {
            dm28 = self.density(&here, &p, b28, xmm, 0.0);
            n2 = join(n2, dm28, zhm, xmm, 28.0);
        }
        // the turbopause, at the same height for most of the other gases
        let turbo = self.level(PDM[1][2], &p);
        // diffusive density of a gas, joined with the mixed one below `limit`; and the latter's base value
        let gas = |me: &mut Self, set: usize, row: usize, mass: f64, alpha: f64, limit: f64| {
            let base = PDM[row][0] * exp(on(21) * me.globe(2 + set)) * PD[set][0];
            let d = me.density(&here, &p, base, mass, alpha);
            if !mixed || alt > limit { return (d, None); }
            let b = if PDM[row][2] == PDM[1][2] { me.density(&turbo, &p, base, mass - xmm, alpha - 1.0) }
                else { me.density(&me.level(PDM[row][2], &p), &p, base, mass - xmm, alpha - 1.0) };
            (join(d, me.density(&here, &p, b, xmm, 0.0), zhm, xmm, mass), Some(b))
        };
        let dissociation = 1.0 + on(1) * PDL[0][23] * (self.activity.mean_flux - FLUX_REF);

        let (mut he, b) = gas(self, 0, 0, 4.0, -0.38, 200.0);
        if let Some(b) = b { he *= correction(alt, log(b28 * PDM[0][1] / b), PDM[0][5] * PDL[1][1], PDM[0][4] * PDL[1][0]); }

        let (mut o, b) = gas(self, 1, 1, 16.0, 0.0, 300.0);
        if b.is_some() {
            let rl = PDM[1][1] * PDL[1][16] * dissociation;
            o *= correction2(alt, rl, PDM[1][5] * PDL[1][3], PDM[1][4] * PDL[1][2], PDM[1][5] * PDL[1][4]);
            o *= correction(alt, PDM[1][3] * PDL[1][14], PDM[1][7] * PDL[1][13], PDM[1][6] * PDL[1][12]);
        }

        let (mut o2, b) = gas(self, 4, 3, 32.0, 0.0, 250.0);
        if let Some(b) = b { o2 *= correction(alt, log(b28 * PDM[3][1] / b), PDM[3][5] * PDL[1][7], PDM[3][4] * PDL[1][6]); }
        if mixed { o2 *= correction2(alt, PDM[3][3] * PDL[1][23] * dissociation, PDM[3][7] * PDL[1][22], PDM[3][6] * PDL[1][21], PDM[3][7] * PDL[0][22]); }

        let (mut ar, b) = gas(self, 5, 4, 40.0, 0.17, 240.0);
        if let Some(b) = b { ar *= correction(alt, log(b28 * PDM[4][1] / b), PDM[4][5] * PDL[1][9], PDM[4][4] * PDL[1][8]); }

        let (mut h, b) = gas(self, 6, 5, 1.0, -0.38, 320.0);
        if let Some(b) = b {
            h *= correction(alt, log(b28 * PDM[5][1] * (PDL[1][17] * PDL[1][17]).sqrt() / b), PDM[5][5] * PDL[1][11], PDM[5][4] * PDL[1][10]);
            h *= correction(alt, PDM[5][3] * PDL[1][20], PDM[5][7] * PDL[1][19], PDM[5][6] * PDL[1][18]);
        }

        let (mut n, b) = gas(self, 7, 6, 14.0, 0.0, 450.0);
        if let Some(b) = b {
            n *= correction(alt, log(b28 * PDM[6][1] * PDL[0][2] / b), PDM[6][5] * PDL[0][1], PDM[6][4] * PDL[0][0]);
            n *= correction(alt, PDM[6][3] * PDL[0][5], PDM[6][7] * PDL[0][4], PDM[6][6] * PDL[0][3]);
        }

        // atomic oxygen that is hotter than its surroundings
        let hot_base = PDM[7][0] * exp(on(21) * self.globe(10)) * PD[8][0];
        if ground < ZN2[0] { return self.lower([he, n2, o2, ar].map(|d| d * 1.0e6), dm28 * 1.0e6, &tn1, gradient); }
        let t_hot = PDM[7][9] * PDL[0][6];
        let hp = self.profile(t_hot, t_hot, s, &tn1, gradient);
        let (zsht, zmho) = (PDM[7][5], PDM[7][4]);
        let zsho = R_GAS * t_hot / (self.gravity(zmho) * 16.0);
        let hot = self.density(&self.level(alt, &hp), &hp, hot_base, 16.0, 0.0) * exp(-zsht / zsho * (exp((zmho - alt) / zsht) - 1.0));
        mass([he, o, n2, o2, ar, h, n].map(|d| d * 1.0e6)) + AMU * 16.0 * (hot * 1.0e6)
    }

    /// Below 72.5 km, where the gases are mixed. `at72`: helium, nitrogen, oxygen and argon at 72.5 km.
    fn lower(&self, at72: [f64; 4], dm28: f64, tn1: &[f64; 5], gradient: f64) -> f64 {
        let alt = self.at.altitude;
        let on = |i: usize| { let on = |i| self.settings.of::<USUAL>(i); match i { 0 | 1 => on(20), 2 | 9 => on(20) * on(22), _ => on(22) } };
        let node = |i: usize, v: usize| PMA[i][0] * PAVGM[v] / (1.0 - on(i) * self.region(4 + i));
        let slope = |i: usize, v: usize, t: f64, r: f64| PMA[i][0] * PAVGM[v] * (1.0 + on(i) * self.region(4 + i)) * t * t / (r * r);
        let tn2 = [tn1[4], node(0, 0), node(1, 1), node(2, 2)];
        let slope2 = slope(9, 8, tn2[3], PMA[2][0] * PAVGM[2]);
        let xm = PDM[2][4];
        let mut d = dm28;
        let (s2, span) = self.nodes(&ZN2, &tn2, gradient, slope2);
        let x = self.zeta(if alt > ZN2[3] { alt } else { ZN2[3] }, ZN2[0]) / span;
        let gamma = xm * self.gravity(ZN2[0]) * span / R_GAS;
        d *= (tn2[0] / (1.0 / s2.at(x))) * exp(-min(MIN_TEMP, gamma * s2.integral(x)));
        if alt <= ZN3[0] {
            let tn3 = [tn2[3], node(3, 3), node(4, 4), node(5, 5), node(6, 6)];
            let slope3 = slope(7, 7, tn3[4], PMA[6][0] * PAVGM[6]);
            let (s3, span) = self.nodes(&ZN3, &tn3, slope2, slope3);
            let x = self.zeta(alt, ZN3[0]) / span;
            let gamma = xm * self.gravity(ZN3[0]) * span / R_GAS;
            d *= (tn3[0] / (1.0 / s3.at(x))) * exp(-min(MIN_TEMP, gamma * s3.integral(x)));
        }
        let fade = if alt > ZMIX { 1.0 - (ZN2[0] - alt) / (ZN2[0] - ZMIX) } else { 0.0 };
        let [he, dz28, o2, ar] = at72;
        let n2 = d * (1.0 + (dz28 / dm28 - 1.0) * fade);
        let share = |d: f64, part: f64| n2 * part * (1.0 + (d / (dz28 * part) - 1.0) * fade);
        mass([share(he, PDM[0][1]), 0.0, n2, share(o2, PDM[3][1]), share(ar, PDM[4][1]), 0.0, 0.0])
    }
}

/// Mass density of helium, atomic oxygen, nitrogen, oxygen, argon, hydrogen and atomic nitrogen.
fn mass(d: [f64; 7]) -> f64 { AMU * (1..7).fold(MASS[0] * d[0], |sum, i| sum + MASS[i] * d[i]) }

/// Total mass density (kg/m^3).
pub fn density(at: &Place, activity: &Activity, seasons: &mut Seasons) -> f64 {
    seasons.update(at.day_of_year);
    Model::<true>::new(at, activity, &Settings::USUAL, &[0.0; 7], seasons).total()
}

/// The same with other settings and the indices of [`super::SpaceWeather::history`], which count only if the settings say so.
pub fn density_by(at: &Place, activity: &Activity, settings: &Settings, history: &[f64; 7], seasons: &mut Seasons) -> f64 {
    seasons.update(at.day_of_year);
    Model::<false>::new(at, activity, settings, history, seasons).total()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_negative_switch_takes_the_last_days() {
        assert_eq!([-2, -1, 0, 1, 2].map(|value| Settings::USUAL.with_switch(9, value).unwrap().by_history()), [false, true, false, false, false]);
    }
}
