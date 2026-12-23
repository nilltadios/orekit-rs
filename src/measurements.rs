//! Measurements of a satellite from a station on the ground, with the time the signal travels: ranges, range rates and angles.
//! From the given state to the time of the signal, the satellite moves on its orbit with a constant acceleration by other forces, as in Orekit.
mod correction;
mod filtering;
mod partials;
pub use correction::Correction;
pub use filtering::{is_close, is_above};
pub(crate) use partials::estimate;
pub use partials::measure_with_derivatives;

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::{Earth, Transform};
use crate::ground::Station;
use crate::math::fast::{asin, atan2, normalize_angle, sin_cos};
use crate::math::{Rotation, Vector3};
use crate::orbits::cartesian;
use crate::time::Epoch;

/// Speed of light (m/s).
pub const C: f64 = 299_792_458.0;
const PER_C: f64 = 1.0 / C;

/// A satellite in GCRF. Its acceleration may be left at zero if there are no forces but the central attraction.
#[derive(Clone, Copy, Debug)]
pub struct Satellite { pub date: Epoch, pub position: Vector3, pub velocity: Vector3, pub acceleration: Vector3, pub mu: f64 }

impl Satellite {
    /// Two-body motion, and what other forces add if their acceleration stays the same.
    fn at(&self, date: Epoch) -> Option<(Vector3, Vector3)> { self.after(date.since(self.date)).map(|s| (s.position, s.velocity)) }

    pub(crate) fn after(&self, dt: f64) -> Option<Self> {
        let date = self.date.shifted(dt);
        if dt == 0.0 { return Some(Self { date, ..*self }); }
        let (p, v) = cartesian::shifted(self.position, self.velocity, self.mu, dt)?;
        if !has_other_forces(self.position, self.acceleration, self.mu) { return Some(Self { date, position: p, velocity: v, acceleration: Vector3::ZERO, ..*self }); }
        let r = self.position.norm();
        let other = self.acceleration + self.position.scale(self.mu / (r * r * r));
        let position = other.scale(dt * dt / 2.0) + p;
        let r2 = position.norm_sq();
        Some(Self { date, position, velocity: other.scale(dt) + v, acceleration: other + p.scale(-self.mu / (r2 * r2.sqrt())), ..*self })
    }
    /// The date a state has after a shift to `date`, which goes through a rounded number of seconds.
    fn stamp(&self, date: Epoch) -> Epoch { self.date.shifted(date.since(self.date)) }
}

/// Whether an acceleration is more than the central attraction. Zero counts as unknown.
fn has_other_forces(p: Vector3, a: Vector3, mu: f64) -> bool {
    let (tolerance, a) = (mu * 1e-9, a.scale(p.norm_sq()));
    // written like this for numbers that are not
    let known = !(a.norm() < tolerance);
    known && (a + p.normalize().scale(mu)).norm() > tolerance
}

/// A station that measures, with a perfect clock.
#[derive(Clone, Copy, Debug)]
pub struct Observer { station: Station, origin: Vector3, ellipsoid: Ellipsoid }

impl Observer {
    /// From geodetic coordinates, which go to Earth-fixed ones and back first, since Orekit adds offsets to those.
    pub fn new(ellipsoid: Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        let base = Station::new(&ellipsoid, latitude, longitude, altitude);
        let origin = base.rotation.apply_inverse(-base.rotation.apply(base.offset));
        let p = ellipsoid.geodetic(origin);
        Self { station: Station::new(&ellipsoid, p.latitude, p.longitude, p.altitude), origin, ellipsoid }
    }

    /// Position and velocity in GCRF.
    fn at(&self, earth: &Earth, date: Epoch) -> (Vector3, Vector3) {
        let s = self.station.at_rest().after(&earth.gcrf_to_itrf(date, None));
        Transform { translation: s.offset, velocity: s.drift, spin: s.spin }.inverse().position_velocity(Vector3::ZERO, Vector3::ZERO)
    }
}

/// What is measured; `date` is when the signal arrives at the station.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// Distance (m), or half the way of a signal that the satellite returns.
    Range { two_way: bool },
    /// Rate of the same (m/s).
    RangeRate { two_way: bool },
    /// Azimuth and elevation (rad), the first within half a turn of `near`.
    AzimuthElevation { near: f64 },
    /// Right ascension and declination in the frame that `axes` leads to from GCRF, the first within half a turn of `near`.
    RaDec { near: f64, axes: Rotation },
}

/// Seconds a signal needs from where `emitter` was to `receiver`. `guess` is an estimate of when it left, `offset` seconds before it
/// arrived. `warm` counts one more iteration, as Orekit does when it starts from a known solution.
fn delay(receiver: Vector3, guess: Epoch, offset: f64, warm: bool, emitter: impl Fn(Epoch) -> Option<Vector3>) -> Option<f64> {
    let (mut delay, mut previous) = (offset, 0.0_f64);
    for count in usize::from(warm).. {
        if count != 0 && (count > 10 || (previous - delay).abs() <= 2.0 * ulp(delay)) { break; }
        previous = delay;
        delay = receiver.distance(emitter(guess.shifted(offset - delay))?) * PER_C;
    }
    Some(delay)
}

fn ulp(x: f64) -> f64 { let x = x.abs(); x.next_up() - x }

/// A signal that arrives at `date` at a station at `receiver`.
struct Signal<'a> { satellite: &'a Satellite, date: Epoch, receiver: Vector3 }

impl Signal<'_> {
    fn position(&self, date: Epoch) -> Option<Vector3> { Some(self.satellite.at(date)?.0) }

    /// Travel time from the satellite, without an estimate.
    fn first(&self) -> Option<f64> {
        let guess = self.date.shifted(-(self.receiver - self.position(self.date)?).norm() * PER_C);
        self.from(guess, false)
    }

    fn from(&self, guess: Epoch, warm: bool) -> Option<f64> { delay(self.receiver, guess, self.date.since(guess), warm, |d| self.position(d)) }

    /// Travel times from the station to the satellite and back, given when the signal left both of them.
    fn return_trip(&self, back: Epoch, start: Option<Epoch>, warm: bool, station: impl Fn(Epoch) -> Vector3) -> Option<[f64; 2]> {
        let second = self.from(back, warm)?;
        let relay = self.date.shifted(-second);
        let guess = start.unwrap_or(relay);
        Some([delay(self.position(relay)?, guess, relay.since(guess), warm, |d| Some(station(d)))?, second])
    }
}

/// The measurement that `satellite` should give at `date`: one number, or two angles. `None` if the orbit cannot be followed.
pub fn measure(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<[f64; 2]> {
    let (receiver, receiver_velocity) = observer.at(earth, date);
    let signal = Signal { satellite, date, receiver };
    let one = |x: f64| Some([x, 0.0]);
    let station = |d: Epoch| observer.at(earth, d).0;
    match kind {
        Kind::Range { two_way: false } => one(date.since(satellite.stamp(date.shifted(-signal.first()?))) * C),
        Kind::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, false, station)?;
            one(date.since(date.shifted(-down).shifted(-up)) * C / 2.0)
        }
        Kind::RangeRate { two_way: false } => {
            let emission = satellite.stamp(date.shifted(-signal.first()?));
            let (p, v) = satellite.at(date.shifted(-signal.from(emission, true)?))?;
            one((receiver_velocity - v).dot((receiver - p).normalize()))
        }
        Kind::RangeRate { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, false, station)?;
            let transit = date.shifted(-down);
            let [up, down] = signal.return_trip(satellite.stamp(transit), Some(transit.shifted(-up)), true, station)?;
            let transit = date.shifted(-down);
            let (p, v) = satellite.at(transit)?;
            let (q, w) = observer.at(earth, transit.shifted(-up));
            one(((receiver - p).normalize().dot(receiver_velocity - v) + (q - p).normalize().dot(w - v)) / 2.0)
        }
        Kind::AzimuthElevation { near } => {
            let emission = date.shifted(-signal.first()?);
            let itrf = earth.gcrf_to_itrf(date, None).rotation;
            let point = observer.ellipsoid.geodetic(itrf.apply(receiver));
            let point = Geodetic::normalized(point.latitude, point.longitude, point.altitude);
            let sight = Signal { receiver: itrf.apply_inverse(observer.ellipsoid.position(&point)), ..signal }.sight(emission)?.normalize();
            let ((sp, cp), (sl, cl)) = (sin_cos(point.latitude), sin_cos(point.longitude));
            let along = |x: Vector3| sight.dot(itrf.apply_inverse(x));
            let azimuth = atan2(along(Vector3::new(-sl, cl, 0.0)), along(Vector3::new(-cl * sp, -sl * sp, cp)));
            Some([wrap(azimuth, near), asin(along(point.zenith()) / sight.norm())])
        }
        Kind::RaDec { near, axes } => {
            let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?.normalize());
            Some([wrap(sight.alpha(), near), sight.delta()])
        }
    }
}

/// Seconds from the date of the satellite's state to when it sent or returned the signal, first found without an estimate.
pub(crate) fn emission(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<f64> {
    let signal = Signal { satellite, date, receiver: observer.at(earth, date).0 };
    let delay = match kind {
        Kind::Range { two_way: true } | Kind::RangeRate { two_way: true } => signal.return_trip(date, None, false, |d| observer.at(earth, d).0)?[1],
        _ => signal.first()?,
    };
    Some(date.shifted(-delay).since(satellite.date))
}

impl Signal<'_> {
    /// Direction the satellite is seen in, given about when the signal left it.
    fn sight(&self, emission: Epoch) -> Option<Vector3> {
        Some((self.position(self.date.shifted(-self.from(emission, true)?))? - self.receiver).normalize())
    }
}

fn wrap(angle: f64, near: f64) -> f64 { angle + (normalize_angle(angle, near) - angle) }

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;

    #[test]
    fn signals_take_the_time_of_their_way() {
        let satellite = Satellite { date: Epoch::J2000, position: Vector3::new(7e6, 0.0, 0.0), velocity: Vector3::new(0.0, 5e3, 5.5e3), acceleration: Vector3::ZERO, mu: MU };
        let receiver = Vector3::new(4e6, 4.9e6, 0.7e6);
        for date in [Epoch::J2000, Epoch::J2000.shifted(-4000.0), Epoch::J2000.shifted(500.0)] {
            let signal = Signal { satellite: &satellite, date, receiver };
            let time = signal.first().unwrap();
            let left = signal.position(date.shifted(-time)).unwrap();
            assert!((left.distance(receiver) - time * C).abs() < 1e-7);
            // from a station that does not move, both ways differ by the motion of the satellite only
            let [up, down] = signal.return_trip(date, None, false, |_| receiver).unwrap();
            assert_eq!(down, time);
            assert!((up - down).abs() * C < 1e-6);
        }
    }

    #[test]
    fn angles_stay_near_the_observed_one() {
        for near in [-9.0, -3.0, 0.0, 4.0, 11.0] {
            let angle = wrap(1.0, near);
            assert!((angle - near).abs() <= std::f64::consts::PI && ((angle - 1.0).sin()).abs() < 1e-12);
        }
    }

    #[test]
    fn a_state_that_is_not_a_number_ends() {
        let nowhere = Vector3::new(f64::NAN, 0.0, 0.0);
        let satellite = Satellite { date: Epoch::J2000, position: nowhere, velocity: nowhere, acceleration: Vector3::ZERO, mu: MU };
        assert!(Signal { satellite: &satellite, date: Epoch::J2000.shifted(9.0), receiver: Vector3::ZERO }.first().is_none_or(f64::is_nan));
    }
}
