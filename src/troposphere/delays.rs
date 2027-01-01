//! Delay models that need nothing but weather.
use super::mapping::FieldShape;
use super::{at_most, bilinear, field_bilinear, field_linear, interval, linear, Delay, Humidity, Weather};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::errors::Error;
use crate::math::fast::{cos, max, min, sin, sin_cos, tan, to_radians};
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::LazyLock;

/// Models of the whole delay. The Saastamoinen models hold the delay constant below 0.05 rad of elevation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Model {
    CanonicalSaastamoinen,
    /// With weather given at any altitude, brought to that of the point.
    ModifiedSaastamoinen,
    /// Optical, with the factor for the wavelength.
    MariniMurray(f64),
    MendesPavlis(MendesPavlis),
    ModifiedHopfield,
}

/// The optical model of Mendes and Pavlis (2004), for one wavelength.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MendesPavlis { hydrostatic: f64, wet: f64 }

const LOW_ELEVATION: f64 = 0.05;

impl Model {
    pub fn marini_murray(micrometres: f64) -> Self {
        let l2 = micrometres * micrometres;
        Self::MariniMurray(0.9650 + (0.0164 + 0.000228 / l2) / l2)
    }

    pub fn mendes_pavlis(micrometres: f64) -> Self { Self::MendesPavlis(MendesPavlis::new(micrometres)) }

    pub fn delay(&self, elevation: f64, point: &Geodetic, w: &Weather) -> Delay {
        match self {
            Self::CanonicalSaastamoinen => canonical_saastamoinen(elevation, point.altitude, w),
            Self::ModifiedSaastamoinen => modified_saastamoinen(elevation, point.altitude, w),
            Self::MariniMurray(factor) => marini_murray(*factor, elevation, point, w),
            Self::MendesPavlis(model) => {
                let (zenith, f) = (model.zenith(point, w), MendesPavlis::mapping(elevation, point, w.temperature));
                Delay { zenith, slant: [zenith[0] * f, zenith[1] * f] }
            }
            Self::ModifiedHopfield => modified_hopfield(elevation, w),
        }
    }
}

/// With derivatives, next to which Orekit rounds in another way. Those of the elevation may be others than those of the place: `lift` turns numbers of the place into such ones.
impl Model {
    /// The weather that the model uses, from that at any altitude.
    pub(super) fn field_weather<T: Scalar>(&self, point: &FieldGeodetic<T>, w: Weather<T>) -> Result<Weather<T>, Error> {
        if *self == Self::ModifiedSaastamoinen { w.field_at_altitude(held(point.altitude, 5000.0), Humidity::Wang1988) } else { Ok(w) }
    }

    /// Hydrostatic and wet delays at zenith, with weather from [`Self::field_weather`].
    pub(super) fn field_zenith<T: Scalar>(&self, point: &FieldGeodetic<T>, w: &Weather<T>) -> [T; 2] {
        match self {
            Self::CanonicalSaastamoinen => saastamoinen_zenith(CANONICAL_L0, w),
            Self::ModifiedSaastamoinen => saastamoinen_zenith(L0, w),
            Self::MariniMurray(factor) => FieldMariniMurray::new(*factor, point, w).delays(T::ONE, |x| x),
            Self::MendesPavlis(model) => model.field_zenith(point, w),
            Self::ModifiedHopfield => field_hopfield(T::ZERO, w, |x| x),
        }
    }

    /// The same along the line of sight.
    pub(super) fn field_slant<T: Scalar, U: Scalar>(&self, elevation: U, point: &FieldGeodetic<T>, w: &Weather<T>, lift: impl Fn(T) -> U + Copy) -> [U; 2] {
        match self {
            Self::CanonicalSaastamoinen => {
                let b = field_linear(&CANONICAL_B[0], &CANONICAL_B[1], held(point.altitude, 6000.0));
                saastamoinen_slant(CANONICAL_L0, lift(b), saastamoinen_zenith(CANONICAL_L0, w).map(lift), field_zenith_angle(elevation))
            }
            Self::ModifiedSaastamoinen => {
                let h = held(point.altitude, 5000.0);
                let z = field_zenith_angle(elevation);
                let [hydrostatic, wet] = saastamoinen_slant(L0, lift(field_linear(&B[0], &B[1], h)), saastamoinen_zenith(L0, w).map(lift), z);
                let z = at_most(z, 0.5 * PI);
                let (heights, angles, corrections) = corrections(h.value(), z.value());
                [hydrostatic, wet + field_bilinear(heights, angles, corrections, lift(h), z)]
            }
            Self::MariniMurray(factor) => FieldMariniMurray::new(*factor, point, w).delays(Scalar::sin(elevation), lift),
            Self::MendesPavlis(model) => {
                let [f, _] = FieldShape::Same(MendesPavlis::field_coefficients(point, w.temperature)).factors(elevation, lift);
                model.field_zenith(point, w).map(|delay| lift(delay) * f)
            }
            Self::ModifiedHopfield => field_hopfield(-elevation + FRAC_PI_2, w, lift),
        }
    }
}

/// An altitude from 0 to a highest one; both are constants, also for an altitude equal to them.
fn held<T: Scalar>(altitude: T, highest: f64) -> T { at_most(altitude.at_least(0.0), highest) }

fn field_zenith_angle<T: Scalar>(elevation: T) -> T { Real::abs(T::from(PI * 0.5) - elevation.at_least(LOW_ELEVATION)) }

fn saastamoinen_zenith<T: Scalar>(l0: f64, w: &Weather<T>) -> [T; 2] { [w.pressure * l0, (w.temperature.inverse() * 1255.0 + 0.05) * w.vapor * l0] }

fn saastamoinen_slant<T: Scalar>(l0: f64, b: T, [hydrostatic, wet]: [T; 2], z: T) -> [T; 2] {
    let (inv_cos, tan) = (Scalar::cos(z).inverse(), z.tan());
    [hydrostatic * inv_cos, (wet - b * tan * tan * l0) * inv_cos]
}

/// What the model of Marini and Murray needs of a place and its weather.
struct FieldMariniMurray<T> { scale: T, b: T, hydrostatic: T, total: T }

impl<T: Scalar> FieldMariniMurray<T> {
    fn new(factor: f64, point: &FieldGeodetic<T>, w: &Weather<T>) -> Self {
        let (p, t) = (w.pressure, w.temperature);
        let c = Scalar::cos(point.latitude * 2.0);
        let k = -(c * 0.00968) + 1.163 - t * 0.00104 + p * 0.0000001435;
        let b = k * (t * p * 1.084e-10) + k * 2.0 * (p * p / t * 4.734e-12) / (k * 3.0 - 1.0);
        let hydrostatic = b + p * 0.00002357;
        Self { scale: ((-(c * 0.0026 + point.altitude * 0.001 * 0.00031) + 1.0) / factor).inverse(), b, hydrostatic, total: hydrostatic + w.vapor * 0.00000141 }
    }

    /// The hydrostatic and wet delays for the sine of an elevation.
    fn delays<U: Scalar>(&self, sine: U, lift: impl Fn(T) -> U) -> [U; 2] {
        let delay = |a: T| lift(self.scale * a) / (sine + ((sine + 0.01) * lift(a) / lift(self.b)).inverse());
        let hydrostatic = delay(self.hydrostatic);
        [hydrostatic, delay(self.total) - hydrostatic]
    }
}

/// Hydrostatic delay at zenith of the modified Saastamoinen model.
pub(super) fn pressure_delay(altitude: f64, w: &Weather) -> f64 { L0 * w.pressure_at(altitude.clamp(0.0, 5000.0)) }

/// What horizontal gradients (north and east hydrostatic, north and east wet) add to the hydrostatic and wet delays.
pub(super) fn field_tilt<T: Scalar>([nh, eh, nw, ew]: [T; 4], azimuth: T, elevation: T) -> [T; 2] {
    let f = (Scalar::sin(elevation) * elevation.tan() + 0.0032).inverse();
    let (s, c) = azimuth.sin_cos();
    [f * (nh * c + eh * s), f * (nw * c + ew * s)]
}

/// The hydrostatic and wet layer of the modified Hopfield model for a zenith angle, see [`modified_hopfield`].
fn field_hopfield<T: Scalar, U: Scalar>(angle: U, w: &Weather<T>, lift: impl Fn(T) -> U) -> [U; 2] {
    let (t, sc) = (w.temperature, angle.sin_cos());
    [field_layer(sc, lift((t - 273.16) * 148.72 + 40136.0), lift(w.pressure / 100.0 * 77.64e-6 / t)), field_layer(sc, U::from(11000.0), lift((t.inverse() * 0.371800 - 12.96e-6) / t))]
}

/// See [`hopfield`].
fn field_layer<T: Scalar>((s, c): (T, T), h: T, n: T) -> T {
    const RE: f64 = 6378137.0;
    let (top, rs, rc) = (h + RE, s * RE, c * RE);
    let r = (top * top - rs * rs).sqrt() - rc;
    let a = -c / h;
    let b = -(s * s) / ((h + h) * RE);
    let (a2, b2) = (a * a, b * b);
    let f = [
        T::ONE, a * 4.0, a2 * 6.0 + b * 4.0, a * 4.0 * (a2 + b * 3.0), a2 * a2 + a2 * 12.0 * b + b2 * 6.0,
        a * 4.0 * b * (a2 + b * 3.0), b2 * (a2 * 6.0 + b * 4.0), a * 4.0 * b * b2,
    ];
    let inner = (1..8).rev().fold(f[7] / 8.0 + r * (b2 * b2 / 9.0), |sum, i| f[i - 1] / i as f64 + r * sum);
    n * (r * inner)
}

/// Slant delays from zenith delays and mapping factors, with gradients (north and east hydrostatic, north and east wet).
pub fn slant(zenith: [f64; 2], factors: [f64; 2], gradients: Option<[f64; 4]>, azimuth: f64, elevation: f64) -> Delay {
    // nothing added is -0, which also leaves the sign of a zero
    let [h, w] = gradients.map_or([-0.0; 2], |[nh, eh, nw, ew]| {
        let f = 1.0 / (sin(elevation) * tan(elevation) + 0.0032);
        let (s, c) = sin_cos(azimuth);
        [f * (nh * c + eh * s), f * (nw * c + ew * s)]
    });
    Delay { zenith, slant: [zenith[0] * factors[0] + h, zenith[1] * factors[1] + w] }
}

fn zenith_angle(elevation: f64) -> f64 { (0.5 * PI - max(elevation, LOW_ELEVATION)).abs() }

fn saastamoinen(l0: f64, b: f64, z: f64, w: &Weather, correction: f64) -> Delay {
    let (inv_cos, tan) = (1.0 / cos(z), tan(z));
    let zh = l0 * w.pressure;
    let zw = l0 * (1255.0 / w.temperature + 0.05) * w.vapor;
    Delay { zenith: [zh, zw], slant: [zh * inv_cos, (zw - l0 * b * tan * tan) * inv_cos + correction] }
}

/// Factor of the zenith delays of the canonical model (m).
const CANONICAL_L0: f64 = 2.2768e-5;

/// Altitudes (m) and the B of the canonical Saastamoinen model there.
static CANONICAL_B: [[f64; 13]; 2] = [
    [0.0, 200.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0, 6000.0],
    [116.0, 113.0, 110.0, 107.0, 104.0, 101.0, 94.0, 88.0, 82.0, 76.0, 66.0, 57.0, 49.0],
];

fn canonical_b(altitude: f64) -> f64 { linear(&CANONICAL_B[0], &CANONICAL_B[1], altitude.clamp(0.0, 6000.0)) }

fn canonical_saastamoinen(elevation: f64, altitude: f64, w: &Weather) -> Delay {
    saastamoinen(CANONICAL_L0, canonical_b(altitude), zenith_angle(elevation), w, -0.0)
}

/// Factor of the zenith delays (m).
const L0: f64 = 2.277e-5;

/// Altitudes (m) and the B of the modified Saastamoinen model there.
static B: [[f64; 9]; 2] = [[0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0], [115.6, 107.9, 100.6, 93.8, 87.4, 81.3, 75.7, 65.4, 56.3]];

fn modified_saastamoinen(elevation: f64, altitude: f64, w: &Weather) -> Delay {
    let h = altitude.clamp(0.0, 5000.0);
    let z = zenith_angle(elevation);
    saastamoinen(L0, linear(&B[0], &B[1], h), z, &w.at_altitude(h, Humidity::Wang1988), slant_correction(h, z))
}

/// Correction of the modified Saastamoinen model (m), by altitude and zenith angle.
fn slant_correction(h: f64, z: f64) -> f64 {
    let z = min(z, 0.5 * PI);
    let (heights, angles, corrections) = corrections(h, z);
    bilinear(heights, angles, corrections, h, z)
}

/// The altitudes and the zenith angles in the table of corrections between which one is, and the corrections there.
fn corrections(h: f64, z: f64) -> ([f64; 2], [f64; 2], [f64; 4]) {
    static HEIGHTS: [f64; 8] = [0.0, 500.0, 1000.0, 1500.0, 2000.0, 3000.0, 4000.0, 5000.0];
    static ANGLES: LazyLock<[f64; 15]> = LazyLock::new(|| {
        [0.0, 60.0, 66.0, 70.0, 73.0, 75.0, 76.0, 77.0, 78.0, 78.5, 79.0, 79.5, 79.75, 80.0, 90.0].map(to_radians)
    });
    #[rustfmt::skip]
    static VALUES: [[f64; 15]; 8] = [
        [0.000, 0.003, 0.006, 0.012, 0.020, 0.031, 0.039, 0.050, 0.065, 0.075, 0.087, 0.102, 0.111, 0.121, 0.121],
        [0.000, 0.003, 0.006, 0.011, 0.018, 0.028, 0.035, 0.045, 0.059, 0.068, 0.079, 0.093, 0.101, 0.110, 0.110],
        [0.000, 0.002, 0.005, 0.010, 0.017, 0.025, 0.032, 0.041, 0.054, 0.062, 0.072, 0.085, 0.092, 0.100, 0.100],
        [0.000, 0.002, 0.005, 0.009, 0.015, 0.023, 0.029, 0.037, 0.049, 0.056, 0.065, 0.077, 0.083, 0.091, 0.091],
        [0.000, 0.002, 0.004, 0.008, 0.013, 0.021, 0.026, 0.033, 0.044, 0.051, 0.059, 0.070, 0.076, 0.083, 0.083],
        [0.000, 0.002, 0.003, 0.006, 0.011, 0.017, 0.021, 0.027, 0.036, 0.042, 0.049, 0.058, 0.063, 0.068, 0.068],
        [0.000, 0.001, 0.003, 0.005, 0.009, 0.014, 0.017, 0.022, 0.030, 0.034, 0.040, 0.047, 0.052, 0.056, 0.056],
        [0.000, 0.001, 0.002, 0.004, 0.007, 0.011, 0.014, 0.018, 0.024, 0.028, 0.033, 0.039, 0.043, 0.047, 0.047],
    ];
    let (i, j) = (interval(&HEIGHTS, h), interval(&*ANGLES, z));
    let (a, b) = (&VALUES[i], &VALUES[i + 1]);
    ([HEIGHTS[i], HEIGHTS[i + 1]], [ANGLES[j], ANGLES[j + 1]], [a[j], a[j + 1], b[j], b[j + 1]])
}

fn marini_murray(factor: f64, elevation: f64, point: &Geodetic, w: &Weather) -> Delay {
    let (p, t) = (w.pressure, w.temperature);
    let c = cos(2.0 * point.latitude);
    let hydrostatic = 0.00002357 * p;
    let k = 1.163 - 0.00968 * c - 0.00104 * t + 0.0000001435 * p;
    let b = 1.084e-10 * p * t * k + 4.734e-12 * p * (p / t) * (2.0 * k) / (3.0 * k - 1.0);
    let scale = factor / (1.0 - 0.0026 * c - 0.00031 * 0.001 * point.altitude);
    let sine = sin(elevation);
    let delay = |a: f64, s: f64| scale * a / (s + b / (a * (s + 0.01)));
    let (total, dry) = (hydrostatic + 0.00000141 * w.vapor + b, hydrostatic + b);
    let (zenith, slant) = (delay(dry, 1.0), delay(dry, sine));
    Delay { zenith: [zenith, delay(total, 1.0) - zenith], slant: [slant, delay(total, sine) - slant] }
}

/// Coefficients of the mapping factor by Mendes and Pavlis: constant, for the temperature, the cosine of the latitude and the altitude.
const MAPPING: [[f64; 4]; 3] = [[12100.8e-7, 1729.5e-9, 319.1e-7, -1847.8e-11], [30496.5e-7, 234.4e-8, -103.5e-6, -185.6e-10], [6877.7e-5, 197.2e-7, -345.8e-5, 106.0e-9]];

impl MendesPavlis {
    pub fn new(micrometres: f64) -> Self {
        let sigma = 1.0 / micrometres;
        let s2 = sigma * sigma;
        let term = |k: f64| (k + s2) / ((k - s2) * (k - s2));
        let s4 = s2 * s2;
        let s6 = s4 * s2;
        Self {
            hydrostatic: 0.01 * (19990.975 * term(238.0185) + 579.55174 * term(57.362)) * 0.99995995,
            wet: 0.003101 * (295.235 + 3.0 * 2.6422 * s2 + 5.0 * -0.032380 * s4 + 7.0 * 0.004028 * s6),
        }
    }

    pub fn zenith(&self, point: &Geodetic, w: &Weather) -> [f64; 2] {
        let site = 1.0 - 0.00266 * cos(2.0 * point.latitude) - 0.00000028 * point.altitude;
        [w.pressure * 0.00002416579 * (self.hydrostatic / site),
         0.000001 * (5.316 * self.wet - 3.759 * self.hydrostatic) * (w.vapor / site)]
    }

    fn field_zenith<T: Scalar>(&self, point: &FieldGeodetic<T>, w: &Weather<T>) -> [T; 2] {
        let site = -(Scalar::cos(point.latitude * 2.0) * 0.00266 + point.altitude * 0.00000028) + 1.0;
        [w.pressure * 0.00002416579 * self.hydrostatic / site, w.vapor / site * (0.000001 * (5.316 * self.wet - 3.759 * self.hydrostatic))]
    }

    /// The coefficients of the mapping factor.
    pub(super) fn field_coefficients<T: Scalar>(point: &FieldGeodetic<T>, temperature: T) -> [T; 3] {
        let (c, t) = (Scalar::cos(point.latitude), temperature - 273.15);
        MAPPING.map(|k| point.altitude * k[3] + c * k[2] + (t * k[1] + k[0]))
    }

    /// The mapping factor, the same for hydrostatic and wet delays.
    pub fn mapping(elevation: f64, point: &Geodetic, temperature: f64) -> f64 {
        let (s, c, t) = (sin(elevation), cos(point.latitude), temperature - 273.15);
        let [a1, a2, a3] = MAPPING.map(|k| k[0] + k[1] * t + k[2] * c + k[3] * point.altitude);
        super::mapping::fraction([a1, a2, a3], s)
    }
}

fn modified_hopfield(elevation: f64, w: &Weather) -> Delay {
    let t = w.temperature;
    let (hd, nd) = (40136.0 + 148.72 * (t - 273.16), 77.64e-6 * (w.pressure / 100.0) / t);
    let (hw, nw) = (11000.0, (-12.96e-6 + 0.371800 / t) / t);
    let at = |angle: f64| { let sc = sin_cos(angle); [hopfield(sc, hd, nd), hopfield(sc, hw, nw)] };
    Delay { zenith: at(0.0), slant: at(0.5 * PI - elevation) }
}

/// Delay in a layer of thickness `h` with refractivity `n` at the bottom, for a zenith angle.
fn hopfield((s, c): (f64, f64), h: f64, n: f64) -> f64 {
    const RE: f64 = 6378137.0;
    let (top, rs, rc) = (RE + h, RE * s, RE * c);
    let r = (top * top - rs * rs).sqrt() - rc;
    let a = -c / h;
    let b = -s * s / (2.0 * h * RE);
    let (a2, b2) = (a * a, b * b);
    let f = [
        1.0, 4.0 * a, 6.0 * a2 + 4.0 * b, 4.0 * a * (a2 + 3.0 * b), a2 * a2 + 12.0 * a2 * b + 6.0 * b2,
        4.0 * a * b * (a2 + 3.0 * b), b2 * (6.0 * a2 + 4.0 * b), 4.0 * a * b * b2,
    ];
    n * (r * (1..8).rev().fold(f[7] / 8.0 + r * (b2 * b2) / 9.0, |sum, i| f[i - 1] / i as f64 + r * sum))
}
