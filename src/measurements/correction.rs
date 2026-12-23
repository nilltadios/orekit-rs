//! What the atmosphere does to measurements from a station on the ground.
use super::partials::{number, quaternion, Orbit, G, V};
use super::{Kind, Observer, Satellite};
use crate::ellipsoid::Geodetic;
use crate::frames::Earth;
use crate::geodetic;
use crate::math::gradient::{Real, Triple};
use crate::math::quaternion::apply;
use crate::refraction::Refraction;
use crate::troposphere::{Model, Weather};

/// An effect on measurements, which Orekit has as a modifier. Others than those named are not changed.
#[derive(Clone, Copy, Debug)]
pub enum Correction {
    /// Delay of ranges and range rates by the modified Saastamoinen model, Marini-Murray or Mendes-Pavlis; for others there are no derivatives and so no estimates.
    /// The weather is that of the station, or at any altitude for the first.
    Troposphere(Model, Weather),
    /// Of the elevation. Its derivatives stay the same.
    Refraction(Refraction),
}

/// Seconds over which the rate of the delay is taken.
const LATER: f64 = 10.0;

/// Orekit adds the rate of the delay twice for a two-way range rate, though the measurement is that of half the way (F97 in docs/UPSTREAM-FINDINGS.md).
fn times(two_way: bool) -> f64 { if two_way { 2.0 } else { 1.0 } }

impl Correction {
    /// Changes the values of a measurement. The satellite sent or returned the signal `dt` seconds after its state.
    pub(crate) fn apply(&self, kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, dt: f64, values: [&mut f64; 2]) -> Option<()> {
        let satellite = &satellite.after(dt)?;
        let [first, second] = values;
        match (self, kind) {
            (Self::Troposphere(model, weather), Kind::Range { .. }) => *first += Path { model, weather, earth, observer }.delay(satellite, 0.0)?.unwrap_or(0.0),
            (Self::Troposphere(model, weather), Kind::RangeRate { two_way }) => {
                let path = Path { model, weather, earth, observer };
                if let Some(now) = path.delay(satellite, 0.0)? { *first += times(two_way) * ((path.delay(satellite, LATER)?? - now) / LATER); }
            }
            (Self::Refraction(refraction), Kind::AzimuthElevation { .. }) => *second += refraction.at(*second),
            _ => {}
        }
        Some(())
    }

    /// Derivatives of the change of the first value with respect to position and velocity at that time, which Orekit takes for those at the date of the measurement.
    pub(crate) fn slopes(&self, kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, dt: f64) -> Option<[f64; 6]> {
        let Self::Troposphere(model, weather) = self else { return Some([0.0; 6]) };
        let path = Path { model, weather, earth, observer };
        let orbit = Orbit::of(&satellite.after(dt)?, 0);
        let change = match kind {
            Kind::Range { .. } => path.slope(orbit, 0.0)?,
            Kind::RangeRate { two_way } => match path.slope(orbit, 0.0)? {
                Some(now) => Some((path.slope(orbit, LATER)?? - now) / LATER * times(two_way)),
                None => None,
            },
            _ => None,
        };
        Some(change.map_or([0.0; 6], |c| c.d))
    }
}

/// How a signal from the satellite gets to the station.
struct Path<'a> { model: &'a Model, weather: &'a Weather, earth: &'a Earth, observer: &'a Observer }

impl Path<'_> {
    /// Delay (m) `dt` seconds after the date of the satellite, or none if it is below the horizon at first.
    fn delay(&self, satellite: &Satellite, dt: f64) -> Option<Option<f64>> {
        let there = satellite.after(dt)?;
        let elevation = self.observer.station.after(self.earth.gcrf_to_itrf(there.date, None).rotation).elevation(there.position);
        let [dry, wet] = self.model.delay(elevation, &self.observer.ellipsoid.geodetic(self.observer.origin), self.weather).slant;
        Some((elevation > 0.0 || dt != 0.0).then_some(dry + wet))
    }

    /// The same with its derivatives.
    fn slope(&self, orbit: Orbit<6>, dt: f64) -> Option<Option<G>> {
        let there = orbit.shifted(number(dt))?;
        let station = self.observer.station.after(self.earth.gcrf_to_itrf(there.date.date, None).rotation);
        let local = Triple(apply(quaternion(station.rotation), (V::from(station.offset) + there.p).0));
        let elevation = Real::asin(local.0[2] / local.norm());
        if elevation.v <= 0.0 && dt == 0.0 { return Some(None); }
        let [latitude, longitude, altitude] = geodetic::coordinates(&self.observer.ellipsoid, V::from(self.observer.origin).0).map(|x: G| x.v);
        self.model.slant_with_derivatives(elevation, &Geodetic { latitude, longitude, altitude }, self.weather).map(Some)
    }
}

#[cfg(test)]
mod tests {
    use super::super::Clock;
    use super::*;
    use crate::ellipsoid::Ellipsoid;
    use crate::frames::Eop;
    use crate::math::Vector3;
    use crate::time::{Epoch, Utc};

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::EMPTY };
        let state = [7e6, 0.0, 3e5, 100.0, 5e3, 5.5e3];
        let at = |s: [f64; 6]| Satellite { date: Epoch::J2000, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::ZERO, mu: 3.986004415e14, clock: Clock::PERFECT };
        let below = Ellipsoid::WGS84.geodetic(earth.gcrf_to_itrf(Epoch::J2000, None).rotation.apply(at(state).position));
        let weather = Weather::standard();
        for (away, model) in [(0.05, Model::ModifiedSaastamoinen), (0.15, Model::ModifiedSaastamoinen), (0.1, Model::marini_murray(0.532)), (-0.2, Model::mendes_pavlis(1.064))] {
            let observer = Observer::new(Ellipsoid::WGS84, below.latitude + away, below.longitude, 300.0);
            let correction = Correction::Troposphere(model, weather);
            for kind in [Kind::Range { two_way: true }, Kind::RangeRate { two_way: false }] {
                let change = |s| { let mut x = [0.0; 2]; let [a, b] = &mut x; correction.apply(kind, &earth, &observer, &at(s), 0.0, [a, b]).unwrap(); x[0] };
                let slopes = correction.slopes(kind, &earth, &observer, &at(state), 0.0).unwrap();
                assert!(change(state) != 0.0);
                for i in 0..6 {
                    let h = if i < 3 { 100.0 } else { 1.0 };
                    let [low, high] = [-h, h].map(|h| { let mut s = state; s[i] += h; change(s) });
                    let size = slopes[i / 3 * 3..][..3].iter().fold(0.0, |m: f64, d| m.max(d.abs()));
                    assert!(((high - low) / (2.0 * h) - slopes[i]).abs() <= 1e-4 * size, "{model:?} {kind:?} {i}: {} {}", (high - low) / (2.0 * h), slopes[i]);
                }
            }
        }
    }
}
