//! The model broadcast by GPS satellites.
use super::{fields, number, Path, ToEarth};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{atan2, cos, powi, sin_cos, TWO_PI};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::apply;
use crate::math::Vector3;
use crate::time::{Epoch, Scale, TimeOffset};
use std::f64::consts::PI;

/// Coefficients of the amplitude and the period of the daily variation.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Klobuchar { pub alpha: [f64; 4], pub beta: [f64; 4] }

impl Klobuchar {
    /// Reads the coefficients from the header of a navigation file (lines ION ALPHA and ION BETA). The error is the
    /// number of the line that cannot be used, or 0 if one is missing.
    pub fn parse(text: &str) -> Result<Self, usize> {
        let (mut alpha, mut beta) = (None, None);
        for (i, line) in text.lines().map(str::trim).enumerate() {
            let read = || {
                let mut f = fields(line).map(|f| number(&f.replace('D', "E")));
                Some([f.next()??, f.next()??, f.next()??, f.next()??])
            };
            if line.ends_with("ALPHA") { alpha = Some(read().ok_or(i + 1)?); }
            if line.ends_with("BETA") { beta = Some(read().ok_or(i + 1)?); }
        }
        alpha.zip(beta).map(|(alpha, beta)| Self { alpha, beta }).ok_or(0)
    }

    /// Delay (m) of a signal of some frequency (Hz) received at a point.
    pub fn delay(&self, date: Epoch, point: &Geodetic, azimuth: f64, elevation: f64, frequency: f64) -> f64 {
        const PER_SEMICIRCLE: f64 = 1.0 / PI;
        let (s, c) = sin_cos(azimuth);
        // angle at the centre of the Earth and place where the signal crosses the ionosphere, in semicircles
        let psi = 0.0137 / (elevation / PI + 0.11) - 0.022;
        let latitude = (point.latitude * PER_SEMICIRCLE + psi * c).clamp(-0.416, 0.416);
        let longitude = point.longitude * PER_SEMICIRCLE + (psi * s / cos(latitude * PI));
        let magnetic = latitude + 0.064 * cos((longitude - 1.617) * PI);
        let polynomial = |k: &[f64; 4]| k[0] + (k[1] + (k[2] + k[3] * magnetic) * magnetic) * magnetic;
        let t = 43200.0 * longitude + in_week(date);
        let local = t - (t / 86400.0).floor() * 86400.0;

        let slant = 1.0 + 16.0 * powi(0.53 - elevation / PI, 3);
        let period = polynomial(&self.beta).max(72000.0);
        let x = 2.0 * PI * (local - 50400.0) / period;
        let mut seconds = slant * (5.0 * 1e-9);
        if x.abs() < 1.570 { seconds += slant * (polynomial(&self.alpha).max(0.0) * (1.0 - powi(x, 2) / 2.0 + powi(x, 4) / 24.0)); }
        powi(1575.42e6 / frequency, 2) * 299792458.0 * seconds
    }

    pub fn path_delay(&self, date: Epoch, path: &Path, frequency: f64) -> f64 {
        path.delay(|p, elevation| {
            let azimuth = atan2(p.x, p.y);
            self.delay(date, &path.base, if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }, elevation, frequency)
        })
    }

    /// The delay between two positions in the Earth-fixed frame with its derivatives, which are those of the `satellite` alone: the lowest point of the way stays the same.
    /// It is rounded differently, as in Orekit.
    pub(crate) fn between_with_derivatives<const N: usize>(&self, earth: &Ellipsoid, date: Epoch, satellite: Triple<Gradient<N>>, receiver: Vector3, frequency: f64) -> Option<Gradient<N>> {
        let [x, y, z] = satellite.0;
        let path = Path::between(earth, [Vector3::new(x.v, y.v, z.v), receiver])?;
        let axes = ToEarth::new(earth, &path.base).0.inverse();
        // Orekit brings the coordinates to the usual ranges once more here
        let base = Geodetic::normalized(path.base.latitude, path.base.longitude, path.base.altitude);
        let q = [axes.rotation.q0, axes.rotation.q1, axes.rotation.q2, axes.rotation.q3].map(Real::constant);
        let [a, b] = [satellite, receiver.into()].map(|p| {
            let p = Triple(apply(q, (Triple::from(axes.offset) + p).0));
            let [x, y, z] = p.0;
            let elevation = Real::asin(z / p.norm());
            if !path.counts(Vector3::new(x.v, y.v, z.v), elevation.v) { return Gradient::ZERO; }
            let azimuth = x.atan2(y);
            self.with_derivatives(date, &base, if azimuth.v < 0.0 { azimuth + Gradient::constant(TWO_PI) } else { azimuth }, elevation, frequency)
        });
        Some(a + b)
    }

    /// See [`Self::delay`].
    pub(super) fn with_derivatives<const N: usize>(&self, date: Epoch, point: &Geodetic, azimuth: Gradient<N>, elevation: Gradient<N>, frequency: f64) -> Gradient<N> {
        let number = <Gradient<N> as Real>::constant;
        let (s, c) = azimuth.sin_cos();
        let turns = elevation / number(PI);
        let psi = ((turns + number(0.11)) / 0.0137).inverse() - number(0.022);
        let latitude = (number(point.latitude * (1.0 / PI)) + psi * c).at_least(-0.416).at_most(0.416);
        let longitude = number(point.longitude * (1.0 / PI)) + psi * s / (latitude * PI).sin_cos().1;
        let magnetic = latitude + ((longitude - number(1.617)) * PI).sin_cos().1 * 0.064;
        let polynomial = |k: &[f64; 4]| magnetic * (magnetic * (magnetic * k[3] + number(k[2])) + number(k[1])) + number(k[0]);
        let t = longitude * 43200.0 + number(in_week(date));
        let local = t - number((t.v / 86400.0).floor() * 86400.0);
        let slant = (number(0.53) - turns).powi(3) * 16.0 + Gradient::ONE;
        let x = (local - number(50400.0)) * (2.0 * PI) / polynomial(&self.beta).at_least(72000.0);
        let mut seconds = slant * (5.0 * 1e-9);
        if x.v.abs() < 1.570 { seconds = seconds + slant * (polynomial(&self.alpha).at_least(0.0) * (Gradient::ONE - x.powi(2) * 0.5 + x.powi(4) / 24.0)); }
        seconds * 299792458.0 * powi(1575.42e6 / frequency, 2)
    }
}

/// Seconds since the last Sunday began, or seven days more on a Sunday.
fn in_week(date: Epoch) -> f64 {
    let now = Scale::Gps.to_date_time(date);
    let in_day = (TimeOffset::new(now.hour as i64 * 3600 + now.minute as i64 * 60, 0) + now.second).to_f64();
    let week_day = match (now.date.j2000_day() + 6) % 7 { d if d < 1 => d + 7, d => d };
    week_day as f64 * 86400.0 + in_day
}
