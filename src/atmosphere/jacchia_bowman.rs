//! Density by the models of Jacchia and Bowman, JB2006 and JB2008.
use crate::ellipsoid::Geodetic;
use crate::math::fast::{cos, exp, log, log10, pow, sin, sin_cos, to_degrees};
use crate::math::lanes::Lanes;
use crate::math::scalar::Scalar;
use crate::math::vector::linear_combination;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::LazyLock;

/// Solar flux and magnetic activity, as a table of them gives it for a date, with the lags of the model.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C)]
pub struct Indices {
    /// Fluxes, each with its mean over 81 days. JB2006 does without the last pair.
    pub f10: f64, pub f10b: f64, pub s10: f64, pub s10b: f64, pub m10: f64, pub m10b: f64, pub y10: f64, pub y10b: f64,
    /// Index ap for JB2006; the change of temperature by magnetic storms (K) for JB2008.
    pub storm: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Version { Jb2006, Jb2008 }

/// Molecular masses of N2, O2, O, Ar, He and H.
pub(super) const MASS: [f64; 6] = [28.0134, 31.9988, 15.9994, 39.9480, 4.0026, 1.00797];
pub(super) const AVOGADRO: f64 = 6.02257e26;
pub(super) const GAS: f64 = 8.31432;
pub(super) const LN_10: f64 = std::f64::consts::LN_10;

/// Density (kg/m3) at a point, with the Sun over some longitude and latitude (rad); NaN below 90 km. `mjd` is the
/// modified Julian day in UTC with its fraction.
pub fn density(version: Version, mjd: f64, sun: (f64, f64), at: &Geodetic, i: &Indices) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if crate::math::lanes::has_avx2() {
        // SAFETY: the processor has AVX2
        return unsafe { density_avx2(version, mjd, sun, at, i) };
    }
    density_impl(version, mjd, sun, at, i)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn density_avx2(version: Version, mjd: f64, sun: (f64, f64), at: &Geodetic, i: &Indices) -> f64 { density_impl(version, mjd, sun, at, i) }

#[inline(always)]
fn density_impl(version: Version, mjd: f64, (sun_lon, sun_lat): (f64, f64), at: &Geodetic, i: &Indices) -> f64 {
    if !(at.altitude >= 90000.0) { return f64::NAN; }
    let km = at.altitude / 1000.0;
    let hour_angle = at.longitude - sun_lon;
    let local = local_exospheric(version.exospheric(i), sun_lat, at.latitude, hour_angle);
    let top = local + version.storm(i) + warming(i.f10, solar_time(hour_angle), at.latitude, km);
    let heat = Heat::new(top);

    // densities at the turbopause, or below it
    let (mean_90, heat_90) = (mean_mass(90.0), heat.low(rise(90.0)));
    let low;
    let lowest = if km >= 105.0 { &*LOWEST } else { low = Stage::new(90.0, km, 0.010, true); &low };
    let (sum, t2, mut z) = lowest.integrate(&heat, mean_90 * gravity(90.0) / heat_90);
    let mean = mean_mass(z);
    let rho = 3.46e-6 * mean * heat_90 / exp(sum / GAS) / (mean_90 * t2);
    let all = AVOGADRO * rho;
    let n = all / mean;
    let dry = all / 28.960;
    let mut ln = [log(0.78110 * dry), log(dry * (1.0 + 0.20955) - n), log(2.0 * (n - dry)), log(9.3400e-3 * dry), log(1.2890e-5 * dry), 0.0];
    if km <= 105.0 { ln[5] = ln[4] - 25.0; } else {
        // each gas by itself from there, to 500 km and to the point, or to the point and on to 500 km
        let middle;
        let below = if km >= 500.0 { &*MIDDLE } else { middle = Stage::after(lowest, km, 0.025); &middle };
        let (sum2, t3, z3) = below.integrate(&heat, gravity(z) / t2);
        let above = Stage::after(below, km.max(500.0), if km > 500.0 { 0.075 } else { 0.025 });
        let (sum3, t4, z4) = above.integrate(&heat, gravity(z3) / t3);
        z = z4;
        let (warmer, column, sign) = if km <= 500.0 { (log(t3 / t2), sum2 / GAS, 1.0) } else { (log(t4 / t2), (sum2 + sum3) / GAS, -1.0) };
        for (k, ln) in ln[..5].iter_mut().enumerate() {
            let diffusion = if k == 4 { 1.0 + -0.38 } else { 1.0 };
            *ln = *ln - diffusion * warmer - column * MASS[k];
        }
        let t = log10(top);
        ln[5] = LN_10 * ((5.5 * t - 39.40) * t + 73.13 + 6.0) + sign * (log(t4 / t3) + sum3 * MASS[5] / GAS);
    }
    let season = if z < 2000.0 { version.semiannual(day_of_year(mjd), km, i) } else { 0.0 };
    let change = LN_10 * (seasonal_latitude(km, mjd, at.latitude) + season);
    let mut total = Compensated::default();
    for (ln, mass) in ln.iter().zip(MASS) { total.add(exp(ln + change) * mass); }
    total.value() / AVOGADRO * high_correction(km, i.f10b)
}

impl Version {
    /// How large the change with the time of year is, and how it goes.
    pub(super) const SIZE_2006: [f64; 6] = [0.111613, -0.159000e-02, 0.126190e-01, -0.100064e-01, -0.237509e-04, 0.260759e-04];
    pub(super) const WAVE_2006: [f64; 23] = [-0.833646, -0.265450, 0.467603, -0.299906, -0.105451, -0.165537e-01, -0.380037e-01, -0.150991e-01,
        -0.541280e-01, 0.119554e-01, 0.437544e-02, -0.369016e-02, 0.206763e-02, -0.142888e-02, -0.867124e-05, 0.189032e-04,
        0.156988e-03, 0.491286e-03, -0.391484e-04, -0.126854e-04, 0.134078e-04, -0.614176e-05, 0.343423e-05];
    pub(super) const SIZE_2008: [f64; 5] = [0.2689, -0.1176e-01, 0.2782e-01, -0.2782e-01, 0.3470e-03];
    pub(super) const WAVE_2008: [f64; 10] = [-0.3633, 0.8506e-01, 0.2401, -0.1897, -0.2554, -0.1790e-01, 0.5650e-03, -0.6407e-03, -0.3418e-02, -0.1252e-02];

    /// What magnetic storms add to the exospheric temperature.
    #[inline(always)]
    pub(super) fn storm(self, i: &Indices) -> f64 {
        match self { Self::Jb2006 => i.storm + 100.0 * (1.0 - exp(-0.08 * i.storm)), Self::Jb2008 => i.storm }
    }

    /// Exospheric temperature at night, without storms.
    pub(super) fn exospheric(self, i: &Indices) -> f64 {
        match self {
            Self::Jb2006 => 379.0 + 3.353 * i.f10b + 0.358 * (i.f10 - i.f10b) + 2.094 * (i.s10 - i.s10b) + 0.343 * (i.m10 - i.m10b),
            Self::Jb2008 => {
                // pow(., 0.25) below 1 only for low flux
                let share = java_min(1.0, pow(i.f10b / 240.0, 0.25));
                let mean = i.f10b * share + i.s10b * (1.0 - share);
                392.4 + 3.227 * mean + 0.298 * (i.f10 - i.f10b) + 2.259 * (i.s10 - i.s10b) + 0.312 * (i.m10 - i.m10b) + 0.178 * (i.y10 - i.y10b)
            }
        }
    }

    /// Change of the decimal logarithm of density with the time of year.
    fn semiannual(self, day: f64, km: f64, i: &Indices) -> f64 {
        let h = km / 1000.0;
        let t = TAU * (day - 1.0) / 365.0;
        match self {
            Self::Jb2006 => {
                const F: [f64; 6] = Version::SIZE_2006;
                const G: [f64; 23] = Version::WAVE_2006;
                let f = i.f10b;
                let size = F[0] + F[1] * f + F[2] * f * h + F[3] * f * h * h + F[4] * f * f * h + F[5] * f * f * h * h;
                let waves: [f64; 8] = std::array::from_fn(|k| { let a = (k / 2 + 1) as f64 * t; if k % 2 == 0 { sin(a) } else { cos(a) } });
                let mut g = G[0];
                for k in 0..8 { g += G[1 + k] * waves[k]; }
                g += G[9] * f;
                for k in 0..8 { g += G[10 + k] * f * waves[k]; }
                let f2 = f * f;
                g += G[18] * f2;
                for k in 0..4 { g += G[19 + k] * f2 * waves[k]; }
                java_max(1.0e-6, size) * g
            }
            Self::Jb2008 => {
                const F: [f64; 5] = Version::SIZE_2008;
                const G: [f64; 10] = Version::WAVE_2008;
                let f = i.f10b - 0.70 * i.s10b - 0.04 * i.m10b;
                let size = F[0] + f * (F[1] + h * (F[2] + F[3] * h + F[4] * f));
                let f = i.f10b - 0.75 * i.s10b - 0.37 * i.m10b;
                let (s, c) = sin_cos(t);
                let (s2, c2) = (linear_combination([s, c], [c, s]), linear_combination([c, -s], [c, s]));
                let g = G[0] + G[1] * s + G[2] * c + G[3] * s2 + G[4] * c2 + f * (G[5] + G[6] * s + G[7] * c + G[8] * s2 + G[9] * c2);
                java_max(1.0e-6, size) * g
            }
        }
    }
}

// Java's min and max return NaN if either value is
fn java_min(a: f64, b: f64) -> f64 { if b.is_nan() { b } else { a.min(b) } }
fn java_max(a: f64, b: f64) -> f64 { if b.is_nan() { b } else { a.max(b) } }

/// The sum of a Java stream of doubles.
#[derive(Default)]
struct Compensated { sum: f64, excess: f64, simple: f64 }

impl Compensated {
    fn add(&mut self, v: f64) {
        let t = v - self.excess;
        let sum = self.sum + t;
        self.excess = (sum - self.sum) - t;
        self.sum = sum;
        self.simple += v;
    }

    fn value(&self) -> f64 {
        let v = self.sum - self.excess;
        if v.is_nan() && self.simple.is_infinite() { self.simple } else { v }
    }
}

/// Temperature over height (km): a cubic up to 125 km, and above it an approach to the exospheric temperature.
struct Heat { t: f64, slope: f64, rest: f64, rate: f64 }

impl Heat {
    fn new(top: f64) -> Self {
        let t = 444.3807 + 0.02385 * top - 392.8292 * exp(-0.0021357 * top);
        let slope = 0.054285714 * (t - 183.0);
        let rest = (top - t) / FRAC_PI_2;
        Self { t, slope, rest, rate: slope / rest }
    }

    fn low(&self, rise: f64) -> f64 { rise * self.slope + self.t }

    #[inline(always)]
    fn at(&self, n: &Nodes) -> Lanes<4> {
        let low = n.height * self.slope + self.t;
        if n.above == [false; 4] { return low; }
        let high = self.t + self.rest * (self.rate * n.height * n.bend).atan2(Lanes::splat(1.0));
        Lanes(std::array::from_fn(|i| if n.above[i] { high.0[i] } else { low.0[i] }))
    }
}

/// The cubic of the temperature up to 125 km.
fn rise(z: f64) -> f64 {
    let dz = z - 125.0;
    ((-9.8204695e-6 * dz - 7.3039742e-4) * dz * dz + 1.0) * dz
}

/// What the integrals need at four heights that does not depend on temperature.
#[derive(Clone, Copy)]
struct Nodes { above: [bool; 4], height: Lanes<4>, bend: Lanes<4>, weight: Lanes<4> }

impl Nodes {
    #[inline(always)]
    fn new(z: [f64; 4], mixed: bool) -> Self {
        let weight = Lanes(z.map(|z| if mixed { mean_mass(z) * gravity(z) } else { gravity(z) }));
        let above = z.map(|z| z - 125.0 > 0.0);
        if above == [false; 4] { return Self { above, height: Lanes(z.map(rise)), bend: Lanes::splat(1.0), weight }; }
        let height = Lanes(std::array::from_fn(|i| if above[i] { z[i] - 125.0 } else { rise(z[i]) }));
        let bend = 1.0 + 4.5e-6 * Lanes(std::array::from_fn(|i| if above[i] { height.0[i] } else { 1.0 })).pow(2.5);
        Self { above, height, bend, weight }
    }
}

/// Heights at which an integral of gravity over temperature takes its values, in steps of a constant ratio.
struct Stage { steps: Steps, table: Vec<(f64, Nodes)>, last: f64, end: f64 }

#[derive(Clone, Copy)]
struct Steps { z: f64, ratio: f64, n: usize, mixed: bool }

/// Those that all points above 105 and 500 km share.
static LOWEST: LazyLock<Stage> = LazyLock::new(|| Stage::new(90.0, 105.0, 0.010, true).tabulated());
static MIDDLE: LazyLock<Stage> = LazyLock::new(|| Stage::after(&LOWEST, 500.0, 0.025).tabulated());

impl Iterator for Steps {
    type Item = (f64, Nodes);

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        self.n = self.n.checked_sub(1)?;
        let mut z = self.z;
        self.z *= self.ratio;
        let dz = 0.25 * (self.z - z);
        Some((dz, Nodes::new(std::array::from_fn(|_| { z += dz; z }), self.mixed)))
    }
}

impl Stage {
    fn new(z: f64, to: f64, step: f64, mixed: bool) -> Self { Self::between(z, z, to, step, mixed) }

    /// From where another ends. The number of steps comes from its last height, which rounding makes a little different.
    fn after(before: &Self, to: f64, step: f64) -> Self { Self::between(before.end, before.last, to, step, false) }

    fn between(z: f64, last: f64, to: f64, step: f64, mixed: bool) -> Self {
        let l = log(to / last);
        let n = (l / step).floor() as i32 + 1;
        let steps = Steps { z, ratio: exp(l / n as f64), n: n.max(0) as usize, mixed };
        // the last height and the end
        let (mut end, mut last) = (z, last);
        for _ in 0..n {
            last = end;
            end *= steps.ratio;
            let dz = 0.25 * (end - last);
            for _ in 0..4 { last += dz; }
        }
        Self { steps, table: Vec::new(), last, end }
    }

    fn tabulated(mut self) -> Self { self.table = self.steps.collect(); self }

    /// The integral, given the first value, and temperature and height where it ends.
    #[inline(always)]
    fn integrate(&self, heat: &Heat, first: f64) -> (f64, f64, f64) {
        if self.table.is_empty() { self.sum(self.steps, heat, first) } else { self.sum(self.table.iter().copied(), heat, first) }
    }

    #[inline(always)]
    fn sum(&self, steps: impl Iterator<Item = (f64, Nodes)>, heat: &Heat, first: f64) -> (f64, f64, f64) {
        const WEIGHTS: [f64; 4] = [1.422222222222222, 0.533333333333333, 1.422222222222222, 0.311111111111111];
        let (mut total, mut value, mut t) = (0.0, first, 0.0);
        for (dz, nodes) in steps {
            let mut sum = 0.311111111111111 * value;
            let ts = heat.at(&nodes);
            let values = nodes.weight / ts;
            for (v, w) in values.0.iter().zip(WEIGHTS) { sum += w * v; }
            (value, t) = (values.0[3], ts.0[3]);
            total += dz * sum;
        }
        (total, t, self.last)
    }
}

/// Mean molecular mass where the air is mixed.
fn mean_mass(z: f64) -> f64 {
    let dz = z - 100.0;
    [1.5044e-6, -1.0210e-5, -1.0056e-5, 1.2840e-4, -8.5586e-2, 28.15204].iter().fold(9.9826e-8, |m, c| dz * m + c)
}

fn gravity(z: f64) -> f64 {
    let r = 1.0 + z / 6356.766;
    9.80665 / (r * r)
}

fn solar_time(hour_angle: f64) -> f64 {
    let t = to_degrees(hour_angle + PI) / 15.0;
    if t >= 24.0 { t - 24.0 } else if t < 0.0 { t + 24.0 } else { t }
}

/// Exospheric temperature with its change over the day.
fn local_exospheric(night: f64, sun_lat: f64, lat: f64, hour_angle: f64) -> f64 {
    let eta = 0.5 * (lat - sun_lat).abs();
    let theta = 0.5 * (lat + sun_lat).abs();
    let tau = hour_angle - 0.64577182 + 0.10471976 * sin(hour_angle + 0.75049158);
    let day = pow(cos(eta), 2.5);
    let dark = pow(sin(theta), 2.5);
    let c = cos(0.5 * tau).abs();
    night * (1.0 + 0.31 * (dark + (day - dark) * c * c * c))
}

/// Day of the year with its fraction, for years from 1950.
pub(super) fn day_of_year<T: Scalar>(mjd: T) -> T {
    let since = mjd - 33281.0;
    let whole = since.value() as i32;
    let day = (whole + 364) % 1461;
    let year = (day / 365).min(3);
    since - whole as f64 + (day - 365 * year + 1) as f64
}

fn seasonal_latitude(km: f64, mjd: f64, lat: f64) -> f64 {
    let phase = ((mjd - 36204.0) / 365.2422) % 1.0;
    let s = sin(lat);
    let h = km - 90.0;
    0.02 * h * exp(-0.045 * h) * if lat >= 0.0 { 1.0 } else { -1.0 } * sin(TAU * phase + 1.72) * s * s
}

/// Factor for more than 1000 km.
fn high_correction(km: f64, f10b: f64) -> f64 {
    const C: [f64; 4] = [0.22, -0.20e-02, 0.115e-02, -0.211e-05];
    if km >= 1500.0 { return C[0] + C[1] * f10b + C[2] * km + C[3] * f10b * km; }
    if km < 1000.0 { return 1.0; }
    let z = (km - 1000.0) * 0.002;
    let f = C[0] + C[1] * f10b + C[2] * 1500.0 + C[3] * f10b * 1500.0;
    let slope = (C[2] + C[3] * f10b) * 500.0;
    1.0 + z * z * (3.0 * f - slope - 3.0 + (slope - 2.0 * f + 2.0) * z)
}

/// Coefficients for the change of the exospheric temperature.
pub(super) const WARM_B: [f64; 19] = [-0.457512297e+01, -0.512114909e+01, -0.693003609e+02, 0.203716701e+03, 0.703316291e+03, -0.194349234e+04,
    0.110651308e+04, -0.174378996e+03, 0.188594601e+04, -0.709371517e+04, 0.922454523e+04, -0.384508073e+04, -0.645841789e+01,
    0.409703319e+02, -0.482006560e+03, 0.181870931e+04, -0.237389204e+04, 0.996703815e+03, 0.361416936e+02];
pub(super) const WARM_C: [f64; 23] = [-0.155986211e+02, -0.512114909e+01, -0.693003609e+02, 0.203716701e+03, 0.703316291e+03, -0.194349234e+04,
    0.110651308e+04, -0.220835117e+03, 0.143256989e+04, -0.318481844e+04, 0.328981513e+04, -0.135332119e+04, 0.199956489e+02,
    -0.127093998e+02, 0.212825156e+02, -0.275555432e+01, 0.110234982e+02, 0.148881951e+03, -0.751640284e+03, 0.637876542e+03,
    0.127093998e+02, -0.212825156e+02, 0.275555432e+01];

/// Change of the exospheric temperature with height, solar time and latitude.
fn warming(f10: f64, solar_time: f64, lat: f64, km: f64) -> f64 {
    use {WARM_B as B, WARM_C as C};
    if !(120.0..=800.0).contains(&km) { return 0.0; }
    let t = solar_time / 24.0;
    let c = cos(lat);
    let f = (f10 - 100.0) / 100.0;
    let poly = |c: &[f64]| c[..c.len() - 1].iter().rev().fold(c[c.len() - 1], |v, c| c + t * v);
    let c1 = || C[0] + f * poly(&C[1..7]) + c * t * poly(&C[7..12]) + c * (C[12] + f * poly(&C[13..16]));
    let c2 = || C[16] + t * c * poly(&C[17..20]) + f * c * poly(&C[20..23]);
    let b1 = |h: f64| B[0] + f * poly(&B[1..7]) + c * (t * poly(&B[7..12]) + h + B[18]);
    let b2 = || poly(&B[12..18]);
    let cubic = |a: f64, b: f64, c: f64, d: f64, z: f64| a + z * (b + z * (c + z * d));
    if km <= 200.0 {
        let v = c2();
        let c = 3.0 * v - c1();
        let z = (km - 120.0) / 80.0;
        z * z * (c + (v - c) * z)
    } else if km <= 240.0 {
        c1() * ((km - 200.0) / 50.0) + c2()
    } else if km <= 300.0 {
        let b = c1();
        let a = b * 0.8 + c2();
        let slope = b2();
        let at_300 = b1(3.0 * slope);
        let c = 3.0 * at_300 - c * slope - 3.0 * a - 2.0 * b;
        cubic(a, b, c, at_300 - a - b - c, (km - 240.0) / 60.0)
    } else if km <= 600.0 {
        b1(km / 100.0 * b2())
    } else {
        let slope = b2();
        let a = b1(6.0 * slope);
        let b = c * slope;
        cubic(a, b, -(3.0 * a + 4.0 * b) / 4.0, (a + b) / 4.0, (km - 600.0) / 100.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The air above 125 km follows another formula, from the first bit on.
    #[test]
    fn heights_just_above_the_border() { assert_eq!(Nodes::new([125.0_f64.next_down(), 125.0, 125.0_f64.next_up(), 125.0005], false).above, [false, false, true, true]); }
}
