//! Delay models that need nothing but weather.
use super::{bilinear, interval, linear, over, Delay, Humidity, Weather, G};
use crate::ellipsoid::Geodetic;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{cos, sin, sin_cos, tan, to_radians};
use crate::math::gradient::{Gradient, Real};
use std::f64::consts::PI;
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

impl Model {
    /// The whole delay along the line of sight with its derivatives, which come from the elevation. It is rounded differently from [`Self::delay`], as in Orekit.
    pub(crate) fn slant_with_derivatives(&self, elevation: G, point: &Geodetic, w: &Weather) -> G {
        let number = <G as Real>::constant;
        let sine = elevation.sin_cos().0;
        let (p, t, e, h) = (w.pressure, w.temperature, w.vapor, point.altitude);
        let zenith_angle = || (number(PI * 0.5) - elevation.at_least(LOW_ELEVATION)).abs();
        match self {
            Self::CanonicalSaastamoinen => {
                let z = zenith_angle();
                let (inv_cos, tan) = (z.sin_cos().1.inverse(), z.tan());
                inv_cos * (p * CANONICAL_L0) + (number(wet_zenith(t, e, CANONICAL_L0)) - tan * canonical_b(h) * tan * CANONICAL_L0) * inv_cos
            }
            Self::ModifiedSaastamoinen => {
                let h = h.clamp(0.0, 5000.0);
                let w = reduced(w, h);
                let z = zenith_angle();
                let (inv_cos, tan) = (z.sin_cos().1.inverse(), z.tan());
                inv_cos * (w.pressure * L0) + ((number(wet_zenith(w.temperature, w.vapor, L0)) - tan * modified_b(h) * tan * L0) * inv_cos + slant_correction(h, z))
            }
            Self::MariniMurray(factor) => { let [h, w] = marini_murray_with_derivatives(*factor, sine, point, w); h + w }
            Self::MendesPavlis(model) => {
                let (factor, [h, w]) = (MendesPavlis::mapping_with_derivatives(sine, point, t), model.differentiable_zenith(point, w));
                factor * h + factor * w
            }
            Self::ModifiedHopfield => { let [h, w] = hopfield_layers_with_derivatives((-elevation + number(0.5 * PI)).sin_cos(), w); h + w }
        }
    }

    /// Delays at zenith, rounded as Orekit does next to numbers with derivatives.
    pub(super) fn differentiable_zenith(&self, point: &Geodetic, w: &Weather) -> [f64; 2] {
        match self {
            Self::CanonicalSaastamoinen => [w.pressure * CANONICAL_L0, wet_zenith(w.temperature, w.vapor, CANONICAL_L0)],
            Self::ModifiedSaastamoinen => {
                let w = reduced(w, point.altitude.clamp(0.0, 5000.0));
                [w.pressure * L0, wet_zenith(w.temperature, w.vapor, L0)]
            }
            Self::MariniMurray(factor) => marini_murray_with_derivatives(*factor, Gradient::<0>::ONE, point, w).map(|d| d.v),
            Self::MendesPavlis(model) => model.differentiable_zenith(point, w),
            Self::ModifiedHopfield => hopfield_layers_with_derivatives((Gradient::<0>::ZERO, Gradient::ONE), w).map(|d| d.v),
        }
    }
}

/// Weather at another altitude, rounded as next to numbers with derivatives.
fn reduced(w: &Weather, h: f64) -> Weather {
    Weather::<Gradient<0>>::fixed(w).field_at_altitude(h.into(), Humidity::Wang1988).map_or(Weather::NAN, |w| w.map(|x| x.v))
}

/// Wet delay at zenith of the Saastamoinen models, rounded as next to numbers with derivatives.
fn wet_zenith(t: f64, vapor: f64, l0: f64) -> f64 { (1.0 / t * 1255.0 + 0.05) * vapor * l0 }

/// The hydrostatic and wet delays for the sine of an elevation.
fn marini_murray_with_derivatives<const N: usize>(factor: f64, sine: Gradient<N>, point: &Geodetic, w: &Weather) -> [Gradient<N>; 2] {
    let (p, t, number) = (w.pressure, w.temperature, <Gradient<N> as Real>::constant);
    let c = cos(point.latitude * 2.0);
    let k = -(c * 0.00968) + 1.163 - t * 0.00104 + p * 0.0000001435;
    let b = k * (t * p * 1.084e-10) + over(k * 2.0 * (over(p * p, t) * 4.734e-12), k * 3.0 - 1.0);
    let scale = 1.0 / ((1.0 - (c * 0.0026 + point.altitude * 0.001 * 0.00031)) / factor);
    let delay = |a: f64| number(scale * a) / (sine + ((sine + number(0.01)) * a / number(b)).inverse());
    let dry = b + p * 0.00002357;
    let hydrostatic = delay(dry);
    [hydrostatic, delay(dry + w.vapor * 0.00000141) - hydrostatic]
}

/// Hydrostatic delay at zenith of the modified Saastamoinen model.
pub(super) fn pressure_delay(altitude: f64, w: &Weather) -> f64 { L0 * w.pressure_at(altitude.clamp(0.0, 5000.0)) }

/// What horizontal gradients (north and east hydrostatic, north and east wet) add to the hydrostatic and wet delays.
pub(super) fn tilt([nh, eh, nw, ew]: [f64; 4], azimuth: G, elevation: G) -> [G; 2] {
    let f = (elevation.sin_cos().0 * elevation.tan() + 0.0032).inverse();
    let (s, c) = azimuth.sin_cos();
    [f * (c * nh + s * eh), f * (c * nw + s * ew)]
}

/// The hydrostatic and wet layer for the sine and cosine of a zenith angle.
fn hopfield_layers_with_derivatives<const N: usize>(sc: (Gradient<N>, Gradient<N>), w: &Weather) -> [Gradient<N>; 2] {
    let t = w.temperature;
    [hopfield_with_derivatives(sc, (t - 273.16) * 148.72 + 40136.0, over(w.pressure / 100.0 * 77.64e-6, t)), hopfield_with_derivatives(sc, 11000.0, over(1.0 / t * 0.371800 - 12.96e-6, t))]
}

/// See [`hopfield`].
fn hopfield_with_derivatives<const N: usize>((s, c): (Gradient<N>, Gradient<N>), h: f64, n: f64) -> Gradient<N> {
    const RE: f64 = 6378137.0;
    let number = <Gradient<N> as Real>::constant;
    let (top, rs, rc) = (h + RE, s * RE, c * RE);
    let r = (number(top * top) - rs * rs).sqrt() - rc;
    let a = -c / number(h);
    let b = -(s * s) / number((h + h) * RE);
    let (a2, b2) = (a * a, b * b);
    let f = [
        Gradient::ONE, a * 4.0, a2 * 6.0 + b * 4.0, a * 4.0 * (a2 + b * 3.0), a2 * a2 + a2 * 12.0 * b + b2 * 6.0,
        a * 4.0 * b * (a2 + b * 3.0), b2 * (a2 * 6.0 + b * 4.0), a * 4.0 * b * b2,
    ];
    r * (1..8).rev().fold(f[7] / 8.0 + r * (b2 * b2 / 9.0), |sum, i| f[i - 1] / i as f64 + r * sum) * n
}

/// Slant delays from zenith delays and mapping factors, with gradients (north and east hydrostatic, north and east wet).
pub fn slant(zenith: [f64; 2], factors: [f64; 2], gradients: Option<[f64; 4]>, azimuth: f64, elevation: f64) -> Delay {
    let [h, w] = gradients.map_or([0.0; 2], |[nh, eh, nw, ew]| {
        let f = 1.0 / (sin(elevation) * tan(elevation) + 0.0032);
        let (s, c) = sin_cos(azimuth);
        [f * (nh * c + eh * s), f * (nw * c + ew * s)]
    });
    Delay { zenith, slant: [zenith[0] * factors[0] + h, zenith[1] * factors[1] + w] }
}

fn zenith_angle(elevation: f64) -> f64 { (0.5 * PI - if elevation > LOW_ELEVATION { elevation } else { LOW_ELEVATION }).abs() }

fn saastamoinen(l0: f64, b: f64, z: f64, w: &Weather, correction: f64) -> Delay {
    let (inv_cos, tan) = (1.0 / cos(z), tan(z));
    let zh = l0 * w.pressure;
    let zw = l0 * (1255.0 / w.temperature + 0.05) * w.vapor;
    Delay { zenith: [zh, zw], slant: [zh * inv_cos, (zw - l0 * b * tan * tan) * inv_cos + correction] }
}

/// Factor of the zenith delays of the canonical model (m).
const CANONICAL_L0: f64 = 2.2768e-5;

/// B of the canonical Saastamoinen model.
fn canonical_b(altitude: f64) -> f64 {
    static H: [f64; 13] = [0.0, 200.0, 400.0, 600.0, 800.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0, 6000.0];
    static B: [f64; 13] = [116.0, 113.0, 110.0, 107.0, 104.0, 101.0, 94.0, 88.0, 82.0, 76.0, 66.0, 57.0, 49.0];
    linear(&H, &B, altitude.clamp(0.0, 6000.0))
}

fn canonical_saastamoinen(elevation: f64, altitude: f64, w: &Weather) -> Delay {
    saastamoinen(CANONICAL_L0, canonical_b(altitude), zenith_angle(elevation), w, 0.0)
}

/// Factor of the zenith delays (m).
const L0: f64 = 2.277e-5;

/// B of the modified Saastamoinen model at an altitude up to 5000 m.
fn modified_b(h: f64) -> f64 {
    static H: [f64; 9] = [0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0];
    static B: [f64; 9] = [115.6, 107.9, 100.6, 93.8, 87.4, 81.3, 75.7, 65.4, 56.3];
    linear(&H, &B, h)
}

fn modified_saastamoinen(elevation: f64, altitude: f64, w: &Weather) -> Delay {
    let h = altitude.clamp(0.0, 5000.0);
    let z = zenith_angle(elevation);
    saastamoinen(L0, modified_b(h), z, &w.at_altitude(h, Humidity::Wang1988), slant_correction(h, z))
}

/// Correction of the modified Saastamoinen model (m), by altitude and zenith angle.
fn slant_correction<T: Real>(h: f64, z: T) -> T {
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
    let z = z.at_most(0.5 * PI);
    let (i, j) = (interval(&HEIGHTS, h), interval(&*ANGLES, z.value()));
    let (a, b) = (&VALUES[i], &VALUES[i + 1]);
    bilinear([HEIGHTS[i], HEIGHTS[i + 1]], [ANGLES[j], ANGLES[j + 1]], [a[j], a[j + 1], b[j], b[j + 1]], h, z)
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

    /// The same, rounded as Orekit does next to numbers with derivatives.
    fn differentiable_zenith(&self, point: &Geodetic, w: &Weather) -> [f64; 2] {
        let site = 1.0 - (cos(point.latitude * 2.0) * 0.00266 + point.altitude * 0.00000028);
        [over(w.pressure * 0.00002416579 * self.hydrostatic, site), over(w.vapor, site) * (0.000001 * (5.316 * self.wet - 3.759 * self.hydrostatic))]
    }

    /// The mapping factor for the sine of an elevation.
    pub(super) fn mapping_with_derivatives(sine: G, point: &Geodetic, temperature: f64) -> G {
        let (c, number) = (cos(point.latitude), <G as Real>::constant);
        let [a1, a2, a3] = MAPPING.map(|k| point.altitude * k[3] + c * k[2] + ((temperature - 273.15) * k[1] + k[0]));
        number(over(a1, over(a2, a3 + 1.0) + 1.0) + 1.0) / (number(a1) / (number(a2) / (sine + number(a3)) + sine) + sine)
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
