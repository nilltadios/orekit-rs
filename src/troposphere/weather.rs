//! Pressure, temperature and humidity.
use super::interval;
use crate::math::fast::{exp, max, pow};
use crate::math::scalar::Scalar;
use std::sync::LazyLock;

/// Weather at some altitude (SI units), of numbers that may have derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Weather<T = f64> {
    pub altitude: T, pub pressure: T, pub temperature: T,
    /// Partial pressure of water vapour (Pa).
    pub vapor: T,
    /// Mean temperature weighted with water vapour (K) and decrease factor of water vapour; NaN if unknown.
    pub mean_temperature: T, pub decrease: T,
}

/// Formulas for the pressure of saturated water vapour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Humidity { Cipm2007, Wang1988, NbsNrc }

const CELSIUS: f64 = 273.15;

/// Steam table (Pa), degree by degree from 0, except that the first value is for 0.01 degrees Celsius.
#[rustfmt::skip]
static STEAM: [f64; 100] = [
    611.73, 657.16, 706.05, 758.13, 813.59, 872.60, 935.37, 1002.09, 1072.97, 1148.25,
    1228.10, 1312.90, 1402.70, 1497.90, 1598.80, 1705.60, 1818.50, 1938.00, 2064.40, 2197.90,
    2338.80, 2487.70, 2644.70, 2810.40, 2985.00, 3169.10, 3362.90, 3567.00, 3781.80, 4007.80,
    4245.50, 4495.30, 4757.80, 5033.50, 5322.90, 5626.70, 5945.40, 6279.50, 6629.80, 6996.90,
    7381.40, 7784.00, 8205.40, 8646.40, 9107.60, 9589.80, 10093.80, 10620.50, 11170.60, 11744.90,
    12344.00, 12970.00, 13623.00, 14303.00, 15012.00, 15752.00, 16522.00, 17324.00, 18159.00, 19028.00,
    19932.00, 20873.00, 21851.00, 22868.00, 23925.00, 25022.00, 26163.00, 27347.00, 28576.00, 29852.00,
    31176.00, 32549.00, 33972.00, 35448.00, 36978.00, 38563.00, 40205.00, 41905.00, 43665.00, 45487.00,
    47373.00, 49324.00, 51342.00, 53428.00, 55585.00, 57815.00, 60119.00, 62499.00, 64958.00, 67496.00,
    70117.00, 72823.00, 75614.00, 78495.00, 81465.00, 84529.00, 87688.00, 90945.00, 94301.00, 97759.00,
];

impl Weather {
    pub(super) const NAN: Self = Self { altitude: f64::NAN, pressure: f64::NAN, temperature: f64::NAN, vapor: f64::NAN, mean_temperature: f64::NAN, decrease: f64::NAN };

    /// 20 degrees Celsius, 1013.25 hPa, half of saturation, at sea level.
    pub fn standard() -> Self {
        let (p, t) = (1013.25 * 100.0, CELSIUS + 20.0);
        Self { altitude: 0.0, pressure: p, temperature: t, vapor: Humidity::Cipm2007.vapor(p, t, 0.5), mean_temperature: f64::NAN, decrease: f64::NAN }
    }

    /// Pressure brought to another altitude.
    pub(super) fn pressure_at(&self, h: f64) -> f64 { self.pressure * pow(1.0 - 2.26e-5 * (h - self.altitude), 5.225) }

    /// The same weather brought to another altitude.
    pub fn at_altitude(&self, h: f64, humidity: Humidity) -> Self {
        let rh = self.vapor / humidity.vapor(self.pressure, self.temperature, 1.0);
        let dh = h - self.altitude;
        let p = self.pressure_at(h);
        let t = self.temperature - 6.5e-3 * dh;
        Self { altitude: h, pressure: p, temperature: t, vapor: humidity.vapor(p, t, rh * exp(-6.396e-4 * dh)), ..*self }
    }

    /// Zenith delays, hydrostatic and wet, by Askne and Nordius; needs the last two fields.
    pub fn zenith_delay(&self) -> [f64; 2] {
        [2.2768e-5 * self.pressure,
         1.0e-6 * (16.5203 + 377600.0 / self.mean_temperature) * 287.0464 * self.vapor / (9.80665 * (self.decrease + 1.0))]
    }
}

/// For numbers with derivatives, next to which Orekit rounds in another way.
impl<T: Scalar> Weather<T> {
    /// The same weather in other numbers.
    pub fn map<U>(self, f: impl Fn(T) -> U) -> Weather<U> {
        let Self { altitude, pressure, temperature, vapor, mean_temperature, decrease } = self;
        Weather { altitude: f(altitude), pressure: f(pressure), temperature: f(temperature), vapor: f(vapor), mean_temperature: f(mean_temperature), decrease: f(decrease) }
    }

    /// Weather without derivatives.
    pub fn fixed(w: &Weather) -> Self { w.map(T::from) }

    /// See [`Weather::at_altitude`]. None where [`Humidity::field_vapor`] gives nothing.
    pub fn field_at_altitude(&self, h: T, humidity: Humidity) -> Option<Self> {
        let rh = self.vapor / humidity.field_vapor(self.pressure, self.temperature, T::ONE)?;
        let dh = h - self.altitude;
        let t = self.temperature - dh * 6.5e-3;
        let p = self.pressure * (-(dh * 2.26e-5) + 1.0).pow(5.225);
        Some(Self { altitude: h, pressure: p, temperature: t, vapor: humidity.field_vapor(p, t, rh * (dh * -6.396e-4).exp())?, ..*self })
    }

    /// See [`Weather::zenith_delay`].
    pub fn field_zenith_delay(&self) -> [T; 2] {
        [self.pressure * 2.2768e-5,
         (self.mean_temperature.inverse() * 377600.0 + 16.5203) * (self.vapor * 287.0464) / ((self.decrease + 1.0) * 9.80665) * 1.0e-6]
    }
}

impl Humidity {
    /// Pressure of water vapour (Pa) at pressure `p`, temperature `t` and relative humidity `rh`, from 0 to 1. The steam
    /// table gives NaN above 99 degrees Celsius.
    pub fn vapor(self, p: f64, t: f64, rh: f64) -> f64 {
        match self {
            Self::Cipm2007 => {
                let saturated = exp(t * (t * 1.2378847e-5 + -1.9121316e-2) + 33.93711047 + -6343.1645 / t);
                rh * cipm_enhancement(p, t) * saturated
            }
            Self::Wang1988 => rh * exp(t * (t * -0.000256908 + 0.213166) + -37.2465) * 100.0,
            Self::NbsNrc => steam(max(t, STEAM_START)) * rh,
        }
    }
}

impl Humidity {
    /// See [`Self::vapor`]. None above 99 degrees Celsius with the steam table.
    pub fn field_vapor<T: Scalar>(self, p: T, t: T, rh: T) -> Option<T> {
        Some(match self {
            Self::Cipm2007 => {
                let saturated = (t * (t * 1.2378847e-5 + -1.9121316e-2) + 33.93711047 + t.inverse() * -6343.1645).exp();
                rh * cipm_enhancement(p, t) * saturated
            }
            Self::Wang1988 => rh * ((T::from(-0.000256908) * t + 0.213166) * t + -37.2465).exp() * 100.0,
            Self::NbsNrc => {
                let t = t.at_least(STEAM_START);
                if t.value() > STEAM_END { return None; }
                steam(t) * rh
            }
        })
    }
}

/// How much more vapour air holds than empty space.
fn cipm_enhancement<T: Scalar>(p: T, t: T) -> T {
    let c = t - CELSIUS;
    p / 100.0 * 3.14e-6 + c * c * 5.6e-7 + 1.00062
}

const STEAM_START: f64 = CELSIUS + 0.01;
const STEAM_END: f64 = CELSIUS + 99.0;

fn steam<T: Scalar>(t: T) -> T {
    static SPLINE: LazyLock<([f64; 100], [[f64; 4]; 99])> = LazyLock::new(|| {
        let x = std::array::from_fn(|i| if i == 0 { STEAM_START } else { CELSIUS + i as f64 });
        (x, spline(&x, &STEAM))
    });
    let (x, pieces) = &*SPLINE;
    if t.value() > STEAM_END { return T::from(f64::NAN); }
    let i = interval(x, t.value());
    let (dt, [a, b, c, d]) = (t - x[i], pieces[i]);
    ((T::from(d) * dt + c) * dt + b) * dt + a
}

/// Natural cubic spline: the coefficients of each piece, constant first.
fn spline<const N: usize, const M: usize>(x: &[f64; N], y: &[f64; N]) -> [[f64; 4]; M] {
    let h: [f64; M] = std::array::from_fn(|i| x[i + 1] - x[i]);
    let (mut mu, mut z) = ([0.0; N], [0.0; N]);
    for i in 1..M {
        let g = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / g;
        z[i] = (3.0 * (y[i + 1] * h[i - 1] - y[i] * (x[i + 1] - x[i - 1]) + y[i - 1] * h[i]) / (h[i - 1] * h[i]) - h[i - 1] * z[i - 1]) / g;
    }
    let (mut pieces, mut next) = ([[0.0; 4]; M], 0.0);
    for j in (0..M).rev() {
        let c = z[j] - mu[j] * next;
        pieces[j] = [y[j], (y[j + 1] - y[j]) / h[j] - h[j] * (next + 2.0 * c) / 3.0, c, (next - c) / (3.0 * h[j])];
        next = c;
    }
    pieces
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_standard_weather() {
        let usual = Weather::standard();
        assert_eq!((usual.altitude, usual.pressure, usual.temperature), (0.0, 101325.0, 293.15));
    }
}
