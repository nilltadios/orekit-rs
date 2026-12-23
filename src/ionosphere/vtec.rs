//! Electron content in spherical harmonics, as the SSR message 201 of the IGS has it.
use super::Path;
use crate::ellipsoid::Geodetic;
use crate::gnss::rtcm::{Ionosphere, Layer};
use crate::math::fast::{asin, atan2, cos, normalize_angle, sin, sin_cos, tan, TWO_PI};
use crate::troposphere::legendre;
use std::f64::consts::{FRAC_PI_2, PI};

/// Radius of the sphere on which the layers are defined (m).
pub(super) const RADIUS: f64 = 6370000.0;
/// Largest degree and order that a message can have, and one more.
pub(super) const SIZE: usize = 17;

impl Ionosphere {
    /// Delay (m) of a signal of some frequency (Hz); NaN for layers of a higher degree than messages can have.
    pub fn path_delay(&self, path: &Path, frequency: f64) -> f64 {
        path.delay(|p, elevation| {
            let azimuth = atan2(p.x, p.y);
            let azimuth = if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth };
            let content = self.layers.iter().fold(0.0, |sum, layer| sum + layer.slant(self.header.time, elevation, azimuth, &path.base));
            40.3e16 * content / (frequency * frequency)
        })
    }
}

impl Layer {
    /// Whether the signal crosses the layer on the other side of the pole; `ca` is the cosine of the azimuth.
    pub(super) fn beyond_pole(&self, psi: f64, ca: f64, latitude: f64) -> bool {
        let (across, r) = (tan(psi) * ca, latitude);
        r >= 0.0 && across > tan(FRAC_PI_2 - r) || r < 0.0 && -across > tan(FRAC_PI_2 + r)
    }

    /// Electron content (TECU) along a line of sight; `time` is that of the message.
    fn slant(&self, time: f64, elevation: f64, azimuth: f64, point: &Geodetic) -> f64 {
        if self.degree.max(self.order) >= SIZE { return f64::NAN; }
        // angle at the centre of the Earth, and place where the signal crosses the layer
        let ratio = (RADIUS + point.altitude) / (RADIUS + self.height);
        let psi = FRAC_PI_2 - elevation - asin(ratio * cos(elevation));
        let ((sa, ca), (sl, cl), (sp, cp)) = (sin_cos(azimuth), sin_cos(point.latitude), sin_cos(psi));
        let latitude = asin(sl * cp + cl * sp * ca);
        let east = asin(sin(psi) * sa / cos(latitude));
        let longitude = if self.beyond_pole(psi, ca, point.latitude) { point.longitude + PI - east } else { point.longitude + east };
        let in_day = time - (time / 86400.0).floor() * 86400.0;
        let from_sun = normalize_angle(longitude + (in_day - 50400.0) * PI / 43200.0, PI);

        let p = legendre::<SIZE>(sin(latitude));
        let turns: [_; SIZE] = std::array::from_fn(|m| if m <= self.order { sin_cos(m as f64 * from_sun) } else { (0.0, 0.0) });
        let mut content = 0.0;
        for n in 0..=self.degree {
            for m in 0..=n.min(self.order) { content += self.cos[n][m] * (p[n][m] * turns[m].1) + self.sin[n][m] * (p[n][m] * turns[m].0); }
        }
        // a content that is not a number stays so
        let content = if content <= 0.0 { 0.0 } else { content };
        content / sin(elevation + psi)
    }
}
