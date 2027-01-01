//! The same satellites with derivatives by any parameters: Orekit's `FieldIntelsatElevenElements` and the formula of `FieldIntelsatElevenElementsPropagator`.
use super::{EARTH_RATE, HALF_DEGREE, MU, SYNCHRONOUS_RADIUS_KM};
use crate::coordinates::{FieldPlace, Triple};
use crate::errors::Error;
use crate::frames::dual::Timed;
use crate::math::scalar::{Derivative2, Scalar};
use crate::orbits::field::FieldOrbit;
use crate::propagation::Variables;
use crate::time::FieldEpoch;

/// [`Elements`](super::Elements) with derivatives, in degrees and days.
#[derive(Clone, Copy, Debug)]
pub struct FieldElements<T> {
    pub epoch: FieldEpoch<T>,
    /// Mean east longitude, its rate and half its acceleration.
    pub mean: [T; 3],
    /// Amplitudes of the daily waves in longitude, each with its rate: cosine, then sine.
    pub longitude: [[T; 2]; 2],
    /// The same in latitude.
    pub latitude: [[T; 2]; 2],
}

/// Where a satellite is, with rates and accelerations (per second).
#[derive(Clone, Copy, Debug)]
pub struct FieldWhere<T> {
    /// Earth-fixed.
    pub place: FieldPlace<T>,
    /// East longitude and geocentric latitude (degrees), and distance from the Earth's centre (m), each with its first two derivatives by time.
    pub polar: [[T; 3]; 3],
}

impl<T: Scalar> FieldElements<T> {
    /// `propagateInEcef`.
    pub fn at(&self, date: &FieldEpoch<T>) -> FieldWhere<T> {
        let [m0, m1, m2] = self.mean.map(T::part);
        let parts = |waves: [[T; 2]; 2]| waves.map(|w| w.map(T::part));
        let ([cos_lon, sin_lon], [cos_lat, sin_lat]) = (parts(self.longitude), parts(self.latitude));
        let t = Derivative2::variable(date.since(&self.epoch).part()) / 86400.0;
        // an amplitude that changes with time
        let wave = |[size, rate]: [T::Part; 2]| plus(t.times(rate), size);

        let rate = m1 + EARTH_RATE;
        let w = t.times(rate).to_radians();
        let ((s, c), (s2, c2)) = (w.sin_cos(), (w * 2.0).sin_cos());
        let (lat_c, lat_s) = (cos_lat[0], sin_lat[0]);
        let twice = (s2.times((lat_c * lat_c - lat_s * lat_s) * 0.5) - c2.times(lat_c * lat_s)) * HALF_DEGREE;
        let longitude = plus((t * t).times(m2) + t.times(m1), m0) + c * wave(cos_lon) + s * wave(sin_lon) + twice;
        let latitude = c * wave(cos_lat) + s * wave(sin_lat);
        let size = (-(m1 * 2.0 / ((rate - m1) * 3.0)) + 1.0) * SYNCHRONOUS_RADIUS_KM;
        let r = (s.times(cos_lon[0] * HALF_DEGREE) + 1.0 - c.times(sin_lon[0] * HALF_DEGREE)).times(size) * 1000.0;

        let ((s_lon, c_lon), (s_lat, c_lat)) = (longitude.to_radians().sin_cos(), latitude.to_radians().sin_cos());
        let position = [r * c_lat * c_lon, r * c_lat * s_lon, r * s_lat];
        let part = |f: fn(&Derivative2<T::Part>) -> T::Part| Triple(position.each_ref().map(|x| T::whole(f(x))));
        FieldWhere {
            place: FieldPlace { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) },
            polar: [longitude, latitude, r].map(|x| [x.v, x.d, x.dd].map(T::whole)),
        }
    }

    /// `propagateOrbit`: the orbit in an inertial frame, to which `seen` brings what is fixed to the Earth at this date. An error where the change of frame has one, or
    /// where no orbit goes through the place.
    pub fn orbit(&self, date: &FieldEpoch<T>, seen: impl FnOnce(FieldPlace<T>) -> Result<FieldPlace<T>, Error>) -> Result<FieldOrbit<T>, Error> {
        FieldOrbit::from_place(Variables::Cartesian, seen(self.at(date).place)?, *date, T::ZERO + MU)
    }
}

/// Adds a number that does not change with time.
fn plus<T: Scalar>(a: Derivative2<T>, b: T) -> Derivative2<T> { Derivative2 { v: a.v + b, ..a } }
