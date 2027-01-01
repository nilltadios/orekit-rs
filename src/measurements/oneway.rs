//! Signals that are only received, as in satellite navigation.
use super::partials::{delay, Moment, Orbit, Running, Unknowns, AMBIGUITY, V};
use super::passage::End;
use super::{Clock, Current, Observer, Satellite, C};
use crate::errors::Error;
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
    pub(super) fn value<T: Real>(self, w: Way<T>, ambiguity: T) -> T {
        let time = w.time + w.offsets[0] - w.offsets[1];
        match self {
            Self::Range => time * C,
            Self::RangeRate => (w.receiver.1 - w.sender.1).dot((w.receiver.0 - w.sender.0).normalize()) + (w.rates[0] - w.rates[1]) * C,
            Self::Phase { wavelength, .. } => time * (C / wavelength) + ambiguity,
        }
    }

    /// With another ambiguity, see [`super::changed`].
    pub(crate) fn changed(self, now: &Current) -> Self {
        if let Self::Phase { wavelength, ambiguity } = self { Self::Phase { wavelength, ambiguity: now.of(AMBIGUITY, ambiguity) } } else { self }
    }

    pub(super) fn ambiguity(self) -> f64 { if let Self::Phase { ambiguity, .. } = self { ambiguity } else { 0.0 } }
}

/// When a signal was sent and when it arrived, the seconds that it took, how much the clocks of the receiver and the sender are ahead and how fast that grows, where the signal was sent and where the satellite received it.
pub(super) struct Way<T> { pub dates: [Epoch; 2], time: T, offsets: [T; 2], rates: [T; 2], sender: Motion<T>, receiver: Motion<T> }

impl<T: Real> Way<T> {
    pub fn ends(&self) -> [End; 2] {
        let number = |v: Triple<T>| { let [x, y, z] = v.0.map(T::value); Vector3::new(x, y, z) };
        [(self.dates[0], &self.sender), (self.dates[1], &self.receiver)].map(|(date, m)| End::new(date, (number(m.0), number(m.1))))
    }
}

/// To `local`, from a station or a satellite on a known path.
pub(super) fn way(local: &Satellite, date: Epoch, clock: &Clock, sender: impl Fn(Epoch) -> Result<(Vector3, Vector3), Error>) -> Result<Way<f64>, Error> {
    let way = way_between(local, date, clock, sender)?;
    local.reaches(way.dates[1])?;
    Ok(way)
}

/// To `local`, which moves with a constant acceleration from its state to `date`, as Orekit has it here. Between two satellites it does not move the state as well.
pub(super) fn way_between(local: &Satellite, date: Epoch, clock: &Clock, sender: impl Fn(Epoch) -> Result<(Vector3, Vector3), Error>) -> Result<Way<f64>, Error> {
    let arrival = local.clock.correct(date)?;
    let receiver = local.straight(arrival.since(local.date));
    let time = super::delay(receiver.0, arrival, 0.0, false, |d| Ok(sender(d)?.0))?;
    let sent = arrival.shifted(-time);
    let [sender, receiver] = [sender(sent)?, receiver].map(|(p, v)| (p.into(), v.into()));
    Ok(Way { dates: [sent, arrival], time, offsets: [local.clock.offset(date)?, clock.offset(sent)?], rates: [local.clock.rate(date)?, clock.rate(sent)?], sender, receiver })
}

/// The same with derivatives. The `place` of the sender is rounded differently from the position that goes with its velocity.
pub(super) fn way_with_derivatives<const N: usize>(local: Orbit<N>, date: Moment<N>, [here, there]: [Running<'_, N>; 2], place: impl Fn(Moment<N>) -> Result<V<N>, Error>, sender: impl Fn(Moment<N>) -> Result<(V<N>, V<N>), Error>)
    -> Result<Way<Gradient<N>>, Error> {
    let offset = here.offset(date)?;
    let arrival = date.later(-offset);
    let receiver = local.straight(arrival.since(local.date));
    let time = delay(receiver.p, arrival, Gradient::constant(0.0), false, place)?;
    let sent = arrival.later(-time);
    Ok(Way { dates: [sent.date, arrival.date], time, offsets: [offset, there.offset(sent)?], rates: [here.rate(date)?, there.rate(sent)?], sender: sender(sent)?, receiver: (receiver.p, receiver.v) })
}

/// What `satellite` should measure at `date`, by its clock, of a signal from a sender on a known path, which has another `clock`.
pub fn measure_from<'s>(kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Result<Satellite<'s>, Error>, satellite: &Satellite, date: Epoch) -> Result<f64, Error> {
    Ok(kind.value(way(satellite, date, clock, |d| sender(d).map(|s| (s.position, s.velocity)))?, kind.ambiguity()))
}

/// The same, followed by its derivatives with respect to the position and velocity of the satellite and to those of its three clock terms, the three of the sender and the ambiguity
/// whose bits are set in `chosen`, the lowest first; the others stay zero.
pub fn measure_from_with_derivatives<'s>(kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Result<Satellite<'s>, Error>, satellite: &Satellite, date: Epoch, chosen: u32) -> Result<[f64; 14], Error> {
    let unknowns = Unknowns::bits(6, chosen);
    Ok(kind.value(way_from::<13>(clock, sender, satellite, date, unknowns)?, unknowns.number(6, kind.ambiguity())).row())
}

/// See [`way_with_derivatives`]; variables 0 to 2 are the clock terms of the satellite, then come those of the sender and the ambiguity.
pub(super) fn way_from<'s, const N: usize>(clock: &Clock, sender: impl Fn(Epoch) -> Result<Satellite<'s>, Error>, satellite: &Satellite, date: Epoch, unknowns: Unknowns) -> Result<Way<Gradient<N>>, Error> {
    let moving = |d: Moment<N>| {
        let there = sender(d.date)?;
        let there = Orbit::fixed(&there).straight(d.shift);
        Ok((there.p, there.v))
    };
    let clocks = [unknowns.clock(0, &satellite.clock), unknowns.clock(3, clock)];
    let way = way_with_derivatives(Orbit::whole(satellite, 0), Moment::still(date), clocks, |d| Ok(moving(d)?.0), moving)?;
    satellite.reaches(way.dates[1])?;
    Ok(way)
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

impl Observer<'_> {
    /// East and north in GCRF, which are the dipoles of a receiver there.
    pub fn dipoles(&self, earth: &Earth, date: Epoch) -> [Vector3; 2] {
        let axes = self.at_rest_in_sky(earth, date).rotation;
        [Vector3::PLUS_I, Vector3::PLUS_J].map(|v| axes.apply(v))
    }
}
