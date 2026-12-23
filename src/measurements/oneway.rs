//! Signals that are only received, as in satellite navigation.
use super::partials::{delay, Moment, Orbit, V};
use super::{Observer, Satellite, C};
use crate::frames::Earth;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::fast::normalize_angle;
use crate::math::Vector3;
use crate::time::Epoch;

/// What a satellite measures of a signal that arrives there, from a station or from another satellite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OneWay {
    /// Distance to where the signal was sent (m).
    Range,
    /// Its rate (m/s).
    RangeRate,
    /// The same distance in cycles, of which the first `ambiguity` are unknown to the receiver.
    Phase { wavelength: f64, ambiguity: f64 },
}

/// Position and velocity.
type Motion<T> = (Triple<T>, Triple<T>);

impl OneWay {
    pub(super) fn value<T: Real>(self, time: T, sender: Motion<T>, receiver: Motion<T>) -> T {
        match self {
            Self::Range => time * C,
            Self::RangeRate => (receiver.1 - sender.1).dot((receiver.0 - sender.0).normalize()),
            Self::Phase { wavelength, ambiguity } => time * (C / wavelength) + T::constant(ambiguity),
        }
    }
}

/// Seconds that the signal took, where it was sent and where the satellite received it.
type Way<T> = (T, Motion<T>, Motion<T>);

/// To `local`, which moves with a constant acceleration from its state to `date`, as Orekit has it here.
pub(super) fn way(local: &Satellite, date: Epoch, sender: impl Fn(Epoch) -> Option<(Vector3, Vector3)>) -> Option<Way<f64>> {
    let receiver = local.straight(date.since(local.date));
    let time = super::delay(receiver.0, date, 0.0, false, |d| Some(sender(d)?.0))?;
    let [sender, receiver] = [sender(date.shifted(-time))?, receiver].map(|(p, v)| (p.into(), v.into()));
    Some((time, sender, receiver))
}

/// The same with derivatives. The `place` of the sender is rounded differently from the position that goes with its velocity.
pub(super) fn way_with_derivatives<const N: usize>(local: Orbit<N>, date: Moment<N>, place: impl Fn(Moment<N>) -> Option<V<N>>, sender: impl Fn(Moment<N>) -> Option<(V<N>, V<N>)>)
    -> Option<Way<Gradient<N>>> {
    let receiver = local.straight(date.since(local.date));
    let time = delay(receiver.p, date, Gradient::constant(0.0), false, place)?;
    Some((time, sender(date.later(-time))?, (receiver.p, receiver.v)))
}

/// What `satellite` should measure at `date` of a signal from a sender on a known path.
pub fn measure_from(kind: OneWay, sender: impl Fn(Epoch) -> Option<Satellite>, satellite: &Satellite, date: Epoch) -> Option<f64> {
    let (time, sender, receiver) = way(satellite, date, |d| sender(d).map(|s| (s.position, s.velocity)))?;
    Some(kind.value(time, sender, receiver))
}

/// The same, followed by its derivatives with respect to the position and velocity of the satellite.
pub fn measure_from_with_derivatives(kind: OneWay, sender: impl Fn(Epoch) -> Option<Satellite>, satellite: &Satellite, date: Epoch) -> Option<[f64; 7]> {
    let moving = |d: Moment<6>| {
        let there = sender(d.date)?;
        let there = Orbit::fixed(&there).straight(d.shift);
        Some((there.p, there.v))
    };
    let (time, sender, receiver) = way_with_derivatives(Orbit::whole(satellite, 0), Moment::still(date), |d| Some(moving(d)?.0), moving)?;
    let Gradient { v, d: [a, b, c, d, e, f] } = kind.value(time, sender, receiver);
    Some([v, a, b, c, d, e, f])
}

/// Angle (rad) by which the phase of a circularly polarized signal turns with the antennas, the one nearest to the `previous` one.
/// The signal goes from the first of the `ends` to the second; each antenna has two dipoles in the same frame.
pub fn wind_up(ends: [Vector3; 2], [[i, j], [k, l]]: [[Vector3; 2]; 2], previous: f64) -> f64 {
    let sight = (ends[1] - ends[0]).normalize();
    let across = |v: Vector3| Vector3::combine([1.0, -v.dot(sight)], [v, sight]);
    let receiver = across(k) + sight.cross(l);
    let sender = across(i) - sight.cross(j);
    let angle = sender.angle(receiver).copysign(sight.dot(sender.cross(receiver)));
    normalize_angle(angle, previous)
}

impl Observer {
    /// East and north in GCRF, which are the dipoles of a receiver there.
    pub fn dipoles(&self, earth: &Earth, date: Epoch) -> [Vector3; 2] {
        let axes = self.station.after(earth.gcrf_to_itrf(date, None).rotation).rotation;
        [Vector3::PLUS_I, Vector3::PLUS_J].map(|v| axes.apply_inverse(v))
    }
}
