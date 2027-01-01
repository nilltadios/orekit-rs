//! The model broadcast by GPS satellites.
use super::{fields, larger, Path};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::errors::{Error, Orekit, Part};
use crate::gnss::{header::as_java, Lines};
use crate::math::fast::{atan2, cos, max, powi, sin_cos, TWO_PI};
use crate::math::scalar::Scalar;
use crate::reading::Reading;
use crate::time::{Epoch, FieldEpoch, Scale, TimeOffset};
use crate::troposphere::at_most;
use std::f64::consts::PI;

/// Coefficients of the amplitude and the period of the daily variation.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Klobuchar { pub alpha: [f64; 4], pub beta: [f64; 4] }

impl Klobuchar {
    /// Reads the coefficients from the header of a navigation file (lines ION ALPHA and ION BETA).
    pub fn parse(text: &str) -> Result<Self, Error> { Self::read(text, &mut Reading::strict()) }

    /// Reads the coefficients strictly or like Orekit, which also takes numbers that are not finite.
    pub fn read(text: &str, how: &mut Reading) -> Result<Self, Error> {
        let (mut alpha, mut beta) = (None, None);
        for (i, line) in Lines(text).map(|l| l.trim_matches(|c| c <= ' ')).enumerate() {
            if line.ends_with("ALPHA") { alpha = Some(four(line, i + 1, how)?); }
            if line.ends_with("BETA") { beta = Some(four(line, i + 1, how)?); }
        }
        alpha.zip(beta).map(|(alpha, beta)| Self { alpha, beta }).ok_or_else(|| Error::new(Orekit::NoKlobucharAlphaBetaInFile, [Part::File]))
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
        let period = max(polynomial(&self.beta), 72000.0);
        let x = 2.0 * PI * (local - 50400.0) / period;
        let mut seconds = slant * (5.0 * 1e-9);
        if x.abs() < 1.570 { seconds += slant * (max(polynomial(&self.alpha), 0.0) * (1.0 - powi(x, 2) / 2.0 + powi(x, 4) / 24.0)); }
        powi(1575.42e6 / frequency, 2) * 299792458.0 * seconds
    }

    pub fn path_delay(&self, date: Epoch, path: &Path, frequency: f64) -> f64 {
        path.delay(|p, elevation| {
            let azimuth = atan2(p.x, p.y);
            self.delay(date, &path.base, if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }, elevation, frequency)
        })
    }

    /// The same with derivatives. Of those of the date Orekit takes none.
    pub fn field_delay<T: Scalar>(&self, date: &FieldEpoch<T>, point: &FieldGeodetic<T>, azimuth: T, elevation: T, frequency: f64) -> T {
        let (s, c) = azimuth.sin_cos();
        let pi = T::from(PI);
        let turns = elevation / pi;
        let psi = ((turns + 0.11) / 0.0137).inverse() - 0.022;
        let latitude = at_most((point.latitude * pi.inverse() + psi * c).at_least(-0.416), 0.416);
        let longitude = point.longitude * pi.inverse() + psi * s / Scalar::cos(latitude * pi);
        let magnetic = latitude + Scalar::cos((longitude - 1.617) * pi) * 0.064;
        let polynomial = |k: &[f64; 4]| magnetic * (magnetic * (magnetic * k[3] + k[2]) + k[1]) + k[0];
        let t = longitude * 43200.0 + in_week(date.date);
        let local = t - (t / 86400.0).floor() * 86400.0;
        let slant = (-turns + 0.53).powi(3) * 16.0 + T::ONE;
        let x = (local - 50400.0) * (pi * 2.0) / larger(72000.0, polynomial(&self.beta));
        let mut seconds = slant * (5.0 * 1e-9);
        if x.value().abs() < 1.570 { seconds = seconds + slant * (larger(0.0, polynomial(&self.alpha)) * (T::ONE - x.powi(2) * 0.5 + x.powi(4) / 24.0)); }
        seconds * 299792458.0 * powi(1575.42e6 / frequency, 2)
    }
}

fn four(line: &str, n: usize, how: &mut Reading) -> Result<[f64; 4], Error> {
    let (mut all, mut fields) = ([0.0; 4], fields(line));
    for x in &mut all {
        let field = fields.next().ok_or_else(|| how.stop(Error::unchecked("fewer than four coefficients")))?;
        *x = how.finite(n, as_java(&field.replace('D', "E"))).ok_or_else(|| how.error(n, line))?;
    }
    Ok(all)
}

/// Seconds since the last Sunday began, or seven days more on a Sunday.
fn in_week(date: Epoch) -> f64 {
    let now = Scale::Gps.to_date_time(date);
    let in_day = (TimeOffset::new(now.hour as i64 * 3600 + now.minute as i64 * 60, 0) + now.second).to_f64();
    let week_day = match (now.date.j2000_day() + 6) % 7 { d if d < 1 => d + 7, d => d };
    week_day as f64 * 86400.0 + in_day
}
