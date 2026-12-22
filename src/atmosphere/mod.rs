//! Air density and drag.
mod harris_priester;
pub mod msis;
mod tables;
mod weather;

pub use weather::{Activity, SpaceWeather};

use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Earth, Spin};
use crate::math::{fast, Vector3};
use crate::time::{DateTime, Epoch, Scale, TimeOffset};

#[derive(Clone, Copy)]
pub enum Atmosphere<'a> {
    /// Harris-Priester with the cosine exponent of its day-night bulge: 2 for low inclinations to 6 for polar orbits.
    HarrisPriester { ephemeris: &'a Ephemeris, exponent: f64 },
    /// NRLMSISE-00 with mean solar time and daily magnetic index.
    Nrlmsise00(&'a SpaceWeather),
}

/// Drag on a sphere, or any satellite described by one coefficient.
#[derive(Clone, Copy)]
pub struct Drag<'a> {
    pub atmosphere: Atmosphere<'a>, pub earth: &'a Earth, pub ellipsoid: Ellipsoid,
    /// Cross section (m^2) and drag coefficient.
    pub area: f64, pub coefficient: f64,
}

impl Atmosphere<'_> {
    /// Density (kg/m^3) at an Earth-fixed position; NaN below 100 km for Harris-Priester and outside the dates of the
    /// space weather for NRLMSISE-00. `spin` is the change from GCRF to Earth-fixed.
    pub fn density(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> f64 {
        match self {
            Self::HarrisPriester { ephemeris, exponent } =>
                harris_priester::density(ellipsoid, *exponent, spin.rotation.apply(ephemeris.position(Body::Sun, Moment::new(date))), p),
            Self::Nrlmsise00(weather) => {
                let Some(activity) = weather.at(date) else { return f64::NAN };
                let dut1 = |d| earth.eop.at(d).ut1_utc;
                let ut1 = Scale::Ut1(&earth.utc, &dut1);
                let now = ut1.to_date_time(date);
                let first = crate::time::Date::new(now.date.year, 1, 1).unwrap();
                let g = ellipsoid.geodetic(p);
                let longitude = fast::to_degrees(g.longitude);
                let midnight = match seasons.midnight {
                    Some((day, midnight)) if day == now.date => midnight,
                    _ => ut1.to_epoch(&DateTime { date: now.date, hour: 0, minute: 0, second: TimeOffset::ZERO }),
                };
                seasons.midnight = Some((now.date, midnight));
                let solar_time = date.since(midnight) / 3600.0 + longitude / 15.0;
                let in_day = TimeOffset::new((now.hour * 3600 + now.minute * 60) as i64, 0) + now.second;
                msis::density(&msis::Place {
                    day_of_year: now.date.j2000_day() - first.j2000_day() + 1, sec: in_day.to_f64(),
                    latitude: fast::to_degrees(g.latitude), longitude,
                    solar_time: solar_time - 24.0 * (solar_time / 24.0).floor(), altitude: g.altitude / 1000.0,
                }, &activity, seasons)
            }
        }
    }
}

impl Drag<'_> {
    /// Acceleration for a GCRF state.
    pub fn acceleration(&self, date: Epoch, p: Vector3, v: Vector3, mass: f64, spin: &Spin, seasons: &mut msis::Seasons) -> Vector3 {
        let fixed = spin.position(p);
        self.push(self.density(date, fixed, spin, seasons), fixed, v, mass, spin)
    }

    /// Density at an Earth-fixed position.
    pub fn density(&self, date: Epoch, fixed: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> f64 {
        self.atmosphere.density(self.earth, &self.ellipsoid, date, fixed, spin, seasons)
    }

    /// Acceleration for a known density, at an Earth-fixed position but with the velocity `v` in GCRF.
    pub fn push(&self, density: f64, fixed: Vector3, v: Vector3, mass: f64, spin: &Spin) -> Vector3 {
        // the air turns with the Earth
        let (_, wind) = spin.inverse().position_velocity(fixed, Vector3::ZERO);
        let relative = wind - v;
        relative.scale(relative.norm() * density * self.coefficient * self.area / (2.0 * mass))
    }
}
