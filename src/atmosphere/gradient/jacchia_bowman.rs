//! JB2006 and JB2008 with derivatives; see the version without.
use super::none;
use crate::atmosphere::jacchia_bowman::{Indices, Version, AVOGADRO, GAS, LN_10, MASS};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::Gradient;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Density with the Sun over `sun` (longitude, latitude), at a latitude, longitude and altitude; NaN below 90 km.
pub(super) fn density<const N: usize>(version: Version, mjd: Gradient<N>, [sun_lon, sun_lat]: [Gradient<N>; 2], [lat, lon, altitude]: [Gradient<N>; 3], i: &Indices) -> Gradient<N> {
    type G<const N: usize> = Gradient<N>;
    if !(altitude.v >= 90000.0) { return none(); }
    let km = altitude / 1000.0;
    let eta = size(lat - sun_lat) * 0.5;
    let theta = size(lat + sun_lat) * 0.5;
    let hour_angle = lon - sun_lon;
    let tau = hour_angle - 0.64577182 + (hour_angle + 0.75049158).sin() * 0.10471976;
    let local = local_exospheric(eta, theta, tau, version.exospheric(i));
    let top = local + version.storm(i) + warming(i.f10, solar_time(hour_angle), lat, km);
    let heat = Heat::new(top);

    let start = G::constant_of(90.0);
    let to = if km.v < 105.0 { km } else { G::constant_of(105.0) };
    let (mean_90, heat_90) = (mean_mass(start), heat.at(start));
    let mut walk = Walk { z: start, end: start, value: mean_90 * gravity(start) / heat_90, t: G::ZERO, gravity: G::ZERO, mean: G::ZERO };
    let sum = walk.along::<true>(&heat, (to / start).log(), 0.010);
    let (mean, t2) = (walk.mean, walk.t);
    let rho = mean * 3.46e-6 * heat_90 / ((sum / GAS).exp() * (mean_90 * t2));
    let all = rho * AVOGADRO;
    let n = all / mean;
    let dry = all / 28.960;
    let mut ln = [(dry * 0.78110).log(), (dry * (1.0 + 0.20955) - n).log(), ((n - dry) * 2.0).log(), (dry * 9.3400e-3).log(), (dry * 1.2890e-5).log(), G::ZERO];
    if km.v <= 105.0 { ln[5] = ln[4] - 25.0; } else {
        let high = km.v > 500.0;
        walk.value = walk.gravity / t2;
        let below = if km.v < 500.0 { km } else { G::constant_of(500.0) };
        let sum2 = walk.along::<false>(&heat, (below / walk.z).log(), 0.025);
        let t3 = walk.t;
        let above = if high { km } else { G::constant_of(500.0) };
        let sum3 = walk.along::<false>(&heat, (above / walk.z).log(), if high { 0.075 } else { 0.025 });
        let t4 = walk.t;
        let (warmer, column, sign) = if high { ((t4 / t2).log(), (sum2 + sum3) / GAS, -1.0) } else { ((t3 / t2).log(), sum2 / GAS, 1.0) };
        for (k, ln) in ln[..5].iter_mut().enumerate() { *ln = *ln - warmer * if k == 4 { 1.0 + -0.38 } else { 1.0 } - column * MASS[k]; }
        let t = top.log10();
        let hydrogen = (t * 5.5 - 39.40) * t + 73.13;
        ln[5] = (hydrogen + 6.0) * LN_10 + ((t4 / t3).log() + sum3 * (MASS[5] / GAS)) * sign;
    }
    let season = if walk.z.v < 2000.0 { version.semiannual_moving(day_of_year(mjd), km, i) } else { G::ZERO };
    let change = (seasonal_latitude(km, mjd, lat) + season) * LN_10;
    let mut total = G::ZERO;
    for (ln, mass) in ln.into_iter().zip(MASS) { total = total + (ln + change).exp() * mass; }
    total / AVOGADRO * high_correction(km, i.f10b)
}

/// The number with a positive sign.
fn size<const N: usize>(x: Gradient<N>) -> Gradient<N> { Timed::copysign(x, 1.0) }

impl Version {
    /// Change of the decimal logarithm of density with the time of year.
    fn semiannual_moving<const N: usize>(self, day: Gradient<N>, km: Gradient<N>, i: &Indices) -> Gradient<N> {
        let h = km / 1000.0;
        let t = (day - 1.0) / 365.0 * TAU;
        let (size, wave) = match self {
            Self::Jb2006 => {
                let (f, g) = (Self::SIZE_2006, Self::WAVE_2006);
                let f10 = i.f10b;
                let size = h * (f[2] * f10) + h.square() * (f[3] * f10) + h * (f[4] * f10 * f10) + h.square() * (f[5] * f10 * f10) + (f[0] + f[1] * f10);
                let [a, b, c, d] = [t, t * 2.0, t * 3.0, t * 4.0].map(Timed::sin_cos);
                let waves = [a.0, a.1, b.0, b.1, c.0, c.1, d.0, d.1];
                let mut sum = waves[0] * g[1];
                for k in 1..8 { sum = sum + waves[k] * g[1 + k]; }
                sum = sum + g[9] * f10;
                for k in 0..8 { sum = sum + waves[k] * f10 * g[10 + k]; }
                let f2 = f10 * f10;
                sum = sum + g[18] * f2;
                for k in 0..4 { sum = sum + waves[k] * f2 * g[19 + k]; }
                (size, sum + g[0])
            }
            Self::Jb2008 => {
                let (f, g) = (Self::SIZE_2008, Self::WAVE_2008);
                let index = i.f10b - 0.70 * i.s10b - 0.04 * i.m10b;
                let size = ((h * f[3] + (f[2] + f[4] * index)) * h + f[1]) * index + f[0];
                let index = i.f10b - 0.75 * i.s10b - 0.37 * i.m10b;
                let (s, c) = t.sin_cos();
                let (s2, c2) = (Gradient::combine([s, c], [c, s]), Gradient::combine([c, -s], [c, s]));
                (size, (c2 * g[9] + s2 * g[8] + c * g[7] + s * g[6] + g[5]) * index + (c2 * g[4] + s2 * g[3] + c * g[2] + s * g[1] + g[0]))
            }
        };
        if size.v > 1.0e-6 { wave * size } else { wave * 1.0e-6 }
    }
}

/// Temperature over height; see the version without derivatives.
struct Heat<const N: usize> { t: Gradient<N>, slope: Gradient<N>, rest: Gradient<N>, rate: Gradient<N> }

impl<const N: usize> Heat<N> {
    fn new(top: Gradient<N>) -> Self {
        let t = top * 0.02385 + 444.3807 - (top * -0.0021357).exp() * 392.8292;
        let slope = (t - 183.0) * 0.054285714;
        let rest = (top - t) / FRAC_PI_2;
        Self { t, slope, rest, rate: slope / rest }
    }

    #[inline(always)]
    fn at(&self, z: Gradient<N>) -> Gradient<N> {
        let dz = z - 125.0;
        if dz.v <= 0.0 { return ((dz * -9.8204695e-6 - 7.3039742e-4) * dz * dz + 1.0) * dz * self.slope + self.t; }
        ((dz * dz * dz.sqrt() * 4.5e-6 + 1.0) * dz * self.rate).atan() * self.rest + self.t
    }
}

/// An integral of gravity over temperature that goes on from height to height.
struct Walk<const N: usize> {
    /// The last height, and the end of the last step, which rounding makes a little different.
    z: Gradient<N>, end: Gradient<N>,
    value: Gradient<N>, t: Gradient<N>, gravity: Gradient<N>, mean: Gradient<N>,
}

impl<const N: usize> Walk<N> {
    /// The integral over heights whose logarithms differ by `l`, in steps of about `step`, `MIXED` with the mean molecular mass.
    #[inline(always)]
    fn along<const MIXED: bool>(&mut self, heat: &Heat<N>, l: Gradient<N>, step: f64) -> Gradient<N> {
        const WEIGHTS: [f64; 4] = [1.422222222222222, 0.533333333333333, 1.422222222222222, 0.311111111111111];
        let n = 1 + (l.v / step).floor() as i32;
        let ratio = (l / n as f64).exp();
        let mut total = Gradient::ZERO;
        // rounding can leave no step at all, and then Orekit has no temperature
        self.t = Gradient::ZERO;
        for _ in 0..n {
            self.z = self.end;
            self.end = ratio * self.z;
            let dz = (self.end - self.z) * 0.25;
            let mut sum = self.value * 0.311111111111111;
            for w in WEIGHTS {
                self.z = self.z + dz;
                self.t = heat.at(self.z);
                self.gravity = gravity(self.z);
                self.value = if MIXED { self.mean = mean_mass(self.z); self.mean * self.gravity } else { self.gravity } / self.t;
                sum = sum + self.value * w;
            }
            total = total + dz * sum;
        }
        total
    }
}

#[inline(always)]
fn mean_mass<const N: usize>(z: Gradient<N>) -> Gradient<N> {
    let dz = z - 100.0;
    [1.5044e-6, -1.0210e-5, -1.0056e-5, 1.2840e-4, -8.5586e-2, 28.15204].iter().fold(Gradient::constant_of(9.9826e-8), |m, &c| dz * m + c)
}

#[inline(always)]
fn gravity<const N: usize>(z: Gradient<N>) -> Gradient<N> {
    let r = z / 6356.766 + 1.0;
    (r * r).inverse() * 9.80665
}

fn solar_time<const N: usize>(hour_angle: Gradient<N>) -> Gradient<N> {
    let t = (hour_angle + PI).to_degrees() / 15.0;
    if t.v >= 24.0 { t - 24.0 } else if t.v < 0.0 { t + 24.0 } else { t }
}

fn local_exospheric<const N: usize>(eta: Gradient<N>, theta: Gradient<N>, tau: Gradient<N>, night: f64) -> Gradient<N> {
    let (c, s) = (eta.cos(), theta.sin());
    let day = c.square() * c.sqrt();
    let dark = s.square() * s.sqrt();
    let c = size((tau * 0.5).cos());
    ((dark + (day - dark) * c * c * c) * 0.31 + 1.0) * night
}

fn day_of_year<const N: usize>(mjd: Gradient<N>) -> Gradient<N> { Gradient { v: super::super::jacchia_bowman::day_of_year(mjd.v), ..mjd } }

fn seasonal_latitude<const N: usize>(km: Gradient<N>, mjd: Gradient<N>, lat: Gradient<N>) -> Gradient<N> {
    let phase = (mjd - 36204.0) / 365.2422;
    let phase = phase - phase.v.floor();
    let s = lat.sin();
    let h = km - 90.0;
    h * 0.02 * (h * -0.045).exp() * (phase * TAU + 1.72).sin() * if lat.v >= 0.0 { 1.0 } else { -1.0 } * s * s
}

/// Factor for more than 1000 km.
fn high_correction<const N: usize>(km: Gradient<N>, f10b: f64) -> Gradient<N> {
    const C: [f64; 4] = [0.22, -0.20e-02, 0.115e-02, -0.211e-05];
    if km.v >= 1500.0 { return km * (C[3] * f10b) + km * C[2] + (C[0] + C[1] * f10b); }
    if km.v < 1000.0 { return Gradient::ONE; }
    let z = (km - 1000.0) * 0.002;
    let f = C[0] + C[1] * f10b + C[2] * 1500.0 + C[3] * f10b * 1500.0;
    let slope = (C[2] + C[3] * f10b) * 500.0;
    z * z * (z * (slope - 2.0 * f + 2.0) + (3.0 * f - slope - 3.0)) + 1.0
}

/// Change of the exospheric temperature with height, solar time and latitude.
fn warming<const N: usize>(f10: f64, solar_time: Gradient<N>, lat: Gradient<N>, km: Gradient<N>) -> Gradient<N> {
    use crate::atmosphere::jacchia_bowman::{WARM_B as B, WARM_C as C};
    if !(120.0..=800.0).contains(&km.v) { return Gradient::ZERO; }
    let t = solar_time / 24.0;
    let c = lat.cos();
    let f = (f10 - 100.0) / 100.0;
    let poly = |c: &[f64]| c[1..c.len() - 1].iter().rev().fold(t * c[c.len() - 1], |v, &c| (v + c) * t) + c[0];
    let c1 = || poly(&C[1..7]) * f + poly(&C[7..12]) * t * c + (poly(&C[13..16]) * f + C[12]) * c + C[0];
    let c2 = || poly(&C[17..20]) * c * t + poly(&C[20..23]) * c * f + C[16];
    let b1 = |h: Gradient<N>| poly(&B[1..7]) * f + (poly(&B[7..12]) * t + h + B[18]) * c + B[0];
    let b2 = || poly(&B[12..18]);
    let cubic = |a: Gradient<N>, b: Gradient<N>, c: Gradient<N>, d: Gradient<N>, z: Gradient<N>| a + z * (b + z * (c + z * d));
    let h = km.v;
    if h <= 200.0 {
        let v = c2();
        let c = v * 3.0 - c1();
        let z = (km - 120.0) / 80.0;
        z * z * (c + (v - c) * z)
    } else if h <= 240.0 {
        c1() * ((km - 200.0) / 50.0) + c2()
    } else if h <= 300.0 {
        let b = c1();
        let a = b * 0.8 + c2();
        let slope = b2();
        let at_300 = b1(slope * 3.0);
        let c = at_300 * 3.0 - c * slope - a * 3.0 - b * 2.0;
        cubic(a, b, c, at_300 - a - b - c, (km - 240.0) / 60.0)
    } else if h <= 600.0 {
        b1(km / 100.0 * b2())
    } else {
        let slope = b2();
        let a = b1(slope * 6.0);
        let b = c * slope;
        cubic(a, b, (a * 3.0 + b * 4.0) / -4.0, (a + b) / 4.0, (km - 600.0) / 100.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn logarithm_of_ten() { assert_eq!(LN_10, crate::math::fast::log(10.0)); }
}
