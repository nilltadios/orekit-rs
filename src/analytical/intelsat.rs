//! Geostationary satellites from Intelsat's eleven elements: Orekit's `IntelsatElevenElementsPropagator`.
pub mod field;
use crate::attitude::State;
use crate::frames::dual::Timed;
use crate::math::fast::to_radians;
use crate::math::second::Second;
use crate::math::Vector3;
use crate::time::Epoch;

/// The central attraction (m^3/s^2) of Orekit's orbits of these satellites, that of WGS84.
pub(crate) const MU: f64 = 3.986004418e14;
pub(crate) const SYNCHRONOUS_RADIUS_KM: f64 = 42164.57;
/// Half a degree in radians, rounded as in the definition of the elements.
pub(crate) const HALF_DEGREE: f64 = 0.0087266462;
/// Rotation of the Earth (degrees per day).
pub(crate) const EARTH_RATE: f64 = 360.98564;

/// Eleven elements, in degrees and days.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Elements {
    pub epoch: Epoch,
    /// Mean east longitude, its rate and half its acceleration.
    pub mean: [f64; 3],
    /// Amplitudes of the daily waves in longitude, each with its rate: cosine, then sine.
    pub longitude: [[f64; 2]; 2],
    /// The same in latitude.
    pub latitude: [[f64; 2]; 2],
}

/// Where a satellite is, with rates and accelerations (per second).
#[derive(Clone, Copy, Debug)]
pub struct Place {
    /// Earth-fixed.
    pub state: State,
    /// East longitude and geocentric latitude (degrees), and distance from the Earth's centre (m).
    pub polar: [[f64; 3]; 3],
}

impl Elements {
    pub fn at(&self, date: Epoch) -> Place {
        let [m0, m1, m2] = self.mean;
        let ([[lon_c, lon_c1], [lon_s, lon_s1]], [[lat_c, lat_c1], [lat_s, lat_s1]]) = (self.longitude, self.latitude);
        let t = Second { v: date.since(self.epoch), d: 1.0, dd: 0.0 } * (1.0 / 86400.0);
        let radians = |x: Second| Second { v: to_radians(x.v), d: to_radians(x.d), dd: to_radians(x.dd) };
        let rate = m1 + EARTH_RATE;
        let w = radians(t * rate);
        let ((s, c), (s2, c2)) = (w.sin_cos(), (w * 2.0).sin_cos());

        let twice = (s2 * (0.5 * (lat_c * lat_c - lat_s * lat_s)) - c2 * (lat_c * lat_s)) * HALF_DEGREE;
        let longitude = (t * t * m2 + t * m1).plus(m0) + c * (t * lon_c1).plus(lon_c) + s * (t * lon_s1).plus(lon_s) + twice;
        let latitude = c * (t * lat_c1).plus(lat_c) + s * (t * lat_s1).plus(lat_s);
        let size = SYNCHRONOUS_RADIUS_KM * (1.0 - (2.0 * m1) / (3.0 * (rate - m1)));
        let r = ((s * (HALF_DEGREE * lon_c)).plus(1.0) - c * (HALF_DEGREE * lon_s)) * size * 1000.0;

        let ((s_lon, c_lon), (s_lat, c_lat)) = (radians(longitude).sin_cos(), radians(latitude).sin_cos());
        let p = [r * c_lat * c_lon, r * c_lat * s_lon, r * s_lat];
        let part = |f: fn(&Second) -> f64| Vector3::new(f(&p[0]), f(&p[1]), f(&p[2]));
        Place {
            state: State { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) },
            polar: [longitude, latitude, r].map(|x| [x.v, x.d, x.dd]),
        }
    }
}
