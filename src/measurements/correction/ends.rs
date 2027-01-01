//! Corrections that follow from where the ends of the ways of a signal are.
use super::super::passage::{Case, End};
use super::super::{Kind, Observer, OneWay, Satellite, C};
use super::Correction;
use crate::errors::Error;
use crate::attitude::Motion;
use crate::gnss::antenna::Variations;
use crate::ground::Station;
use crate::lof::Lof;
use crate::math::fast::{log, sin};
use crate::math::{Rotation, Vector3};
use crate::orbits::{mean_motion, Anomaly, Elements, Keplerian};
use crate::time::Epoch;

/// An antenna whose mean phase center is at `center` (m) in axes that `turn` leads to from the local ones, or from GCRF. A station has the axes east, north and up instead, while the center of a receiver in an ANTEX file has the north first.
/// The `variations` of a satellite do not matter for turn-around ranges, as in Orekit.
#[derive(Clone, Copy, Debug)]
pub struct Antenna<'a> { pub center: Vector3, pub local: Option<Lof>, pub turn: Rotation, pub variations: Option<&'a Variations> }

impl Antenna<'_> {
    /// See [`mount`].
    pub fn mounted(&self, given: &Satellite, steps: impl IntoIterator<Item = f64>) -> Result<(Station, &Self), Error> { Ok((mount(given, self.local, self.turn, steps)?, self)) }

    /// How much longer its signal seems by this direction, in the axes that `at` leads from.
    fn variation(&self, at: Station, direction: Vector3) -> Result<f64, Error> { self.variations.map_or(Ok(0.0), |v| v.at(at.rotation.apply_inverse(direction)).ok_or_else(|| Error::unchecked("the phase center has no variation in this direction"))) }
}

/// What a measurement says about the way of a signal.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Sort { Length, /** Both ways of a bistatic range. */ Bistatic, TurnAround, Cycles(f64), Rate, /** Measured by a satellite. */ RateThere, Other }

impl From<OneWay> for Sort {
    fn from(kind: OneWay) -> Self { match kind { OneWay::Range => Self::Length, OneWay::RangeRate => Self::RateThere, OneWay::Phase { wavelength, .. } => Self::Cycles(wavelength) } }
}

impl Sort {
    pub fn of(kind: &Kind) -> Self {
        match *kind {
            Kind::Range { .. } => Self::Length, Kind::BistaticRange { .. } => Self::Bistatic, Kind::TurnAroundRange { .. } => Self::TurnAround,
            Kind::Phase { wavelength, .. } => Self::Cycles(wavelength), Kind::RangeRate { .. } => Self::Rate, Kind::OneWay(kind) => kind.into(), _ => Self::Other,
        }
    }
}

impl Correction<'_> {
    pub(crate) fn matters(&self, sort: Sort) -> bool {
        let way = matches!(sort, Sort::Length | Sort::Cycles(_));
        match self {
            Self::ClockRelativity { .. } => way || matches!(sort, Sort::Rate | Sort::RateThere),
            Self::ClockFlattening { .. } => way,
            Self::Shapiro { .. } => way || sort == Sort::Bistatic,
            Self::Antennas(..) => way || sort == Sort::TurnAround,
            Self::WindUp(_) => matches!(sort, Sort::Cycles(_)),
            _ => false,
        }
    }

    /// What this adds to a measurement whose signal had these `ends`, the first one first. The `satellites` are where Orekit has them then.
    pub(crate) fn by_ends(&self, sort: Sort, ends: &[End], satellites: &[Satellite]) -> Result<f64, Error> {
        // of a time that is missing on the way
        let less = |dt: f64| -(if let Sort::Cycles(wavelength) = sort { dt * (C / wavelength) } else { dt * C });
        Ok(match self {
            Self::ClockRelativity { mu } if matches!(sort, Sort::Rate | Sort::RateThere) => {
                let own = clock_rate(*mu, &satellites[0]);
                if sort == Sort::Rate { return Ok(own * C); }
                (own - if let Some(other) = satellites.get(1) { clock_rate(*mu, other) } else {
                    let (r, v) = (ends[0].position.norm(), ends[0].velocity.norm());
                    clock_rate_at(*mu, 1.0 / (2.0 / r - v * v / mu), r)
                }) * C
            }
            Self::ClockRelativity { .. } => {
                let [a, b] = [ends.len() - 2, ends.len() - 1].map(|i| ends[i].position.dot(ends[i].velocity));
                less(-2.0 / (C * C) * (a - b))
            }
            Self::ClockFlattening { mu, c20, radius } => {
                let End { position, velocity, .. } = ends[ends.len() - 2];
                let k = Keplerian::from_state(position, velocity, *mu, Anomaly::True)?;
                let tilt = sin(k.i);
                less(1.5 * c20 * radius * radius / (C * C) * mean_motion(k.a, *mu) * sin(2.0 * (k.anomaly + k.perigee)) * tilt * tilt)
            }
            Self::Shapiro { mu } => {
                let delay = |a: &End, b: &End| {
                    let (sum, d) = (a.position.norm() + b.position.norm(), a.position.distance(b.position));
                    2.0 * mu / (C * C) * log((sum + d) / (sum - d))
                };
                let first = delay(&ends[0], &ends[1]);
                match (sort, ends) {
                    (Sort::Cycles(wavelength), _) => first / wavelength,
                    // for a bistatic range too, which is the whole way (F191 in docs/UPSTREAM-FINDINGS.md)
                    (_, [_, a, b]) => 0.5 * (first + delay(a, b)),
                    _ => first,
                }
            }
            _ => 0.0,
        })
    }
}

/// How much faster the clock of a satellite is than on average.
fn clock_rate(mu: f64, s: &Satellite) -> f64 {
    let r = s.by_elements().0.norm();
    clock_rate_at(mu, s.elements.map_or_else(|| r / (2.0 - r * s.velocity.norm_sq() / s.mu), |e| e.orbit.a), r)
}

fn clock_rate_at(mu: f64, a: f64, r: f64) -> f64 { -mu * (-2.0 / (C * C)) * (1.0 / a - 1.0 / r) }

/// The axes that `turn` leads to from the `local` ones of a satellite, or from GCRF, `steps` after a given state, one after the other. They turn on with the rate and acceleration that they had there.
pub(super) fn mount(given: &Satellite, local: Option<Lof>, turn: Rotation, steps: impl IntoIterator<Item = f64>) -> Result<Station, Error> {
    let mut satellite = Satellite { acceleration: given.whole_acceleration(), ..*given };
    let mut motion = Motion::still(turn);
    if let Some(local) = local { motion = motion.after(local.motion(satellite.position, satellite.velocity, satellite.acceleration)); }
    for dt in steps { (satellite, motion) = (satellite.after(dt)?, motion.shifted(dt)); }
    Ok(Station { offset: -satellite.by_elements().0, rotation: motion.rotation }.inverse())
}

/// How much longer the way is between two antennas than between the origins of the axes, given how these lead to GCRF.
pub(super) fn longer([(from, sender), (to, receiver)]: [(Station, &Antenna); 2]) -> Result<f64, Error> {
    let way = |start: Vector3, end: Vector3| to.local(end) - from.local(start);
    let between = way(sender.center, receiver.center);
    Ok(between.norm() - way(Vector3::ZERO, Vector3::ZERO).norm() + sender.variation(from, between)? + receiver.variation(to, -between)?)
}

/// What antennas away from the origins of the axes add to a measurement.
pub(super) fn antennas(case: &Case, sort: Sort, own: &Antenna, other: &Antenna) -> Result<f64, Error> {
    let (passage, satellite) = (case.passage, case.satellite);
    let state = passage.satellite(satellite)?;
    let [first, second] = passage.steps;
    let after = |date: Epoch| {
        let steps = [first, second, date.since(state.date)];
        own.mounted(satellite, steps.into_iter().enumerate().filter(|&(i, _)| i != 1 || second != 0.0).map(|s| s.1))
    };
    if sort == Sort::TurnAround { return turn_around(case, own, after); }
    let station = |date: Epoch| (case.observer.at_rest_in_sky(case.earth, date), other);
    let (dates, two_way) = (passage.dates, matches!(case.kind, Kind::Range { two_way: true }));
    // Orekit corrects this date a second time for the clock
    let arrival = case.observer.clock.correct(dates[1 + two_way as usize])?;
    let (there, here) = (after(dates[two_way as usize])?, station(arrival));
    let down = longer([there, here])?;
    if two_way { return Ok(0.5 * (longer([station(dates[0]), there])? + down)); }
    Ok(if let Sort::Cycles(wavelength) = sort { down / wavelength } else { down })
}

fn turn_around<'a>(case: &Case, own: &Antenna, after: impl Fn(Epoch) -> Result<(Station, &'a Antenna<'a>), Error>) -> Result<f64, Error> {
    let Kind::TurnAroundRange { second } = case.kind else { return Err(Error::unchecked("the signal does not turn around")) };
    let (dates, observer) = (case.passage.dates, case.observer);
    let place = |o: &Observer, i: usize| if case.passage.with_derivatives && i != 0 { case.rounded(o, dates[i]).position } else { o.at(case.earth, dates[i]).0 };
    let [start, turn, end] = [place(observer, 0), place(second, 2), place(observer, 4)];
    let [there, back] = [after(dates[1])?.0, after(dates[3])?.0];
    let way = |center: Vector3| {
        let [p, q] = [there.local(center), back.local(center)];
        0.5 * (start.distance(p) + p.distance(turn) + turn.distance(q) + q.distance(end))
    };
    Ok(way(own.center) - way(Vector3::ZERO))
}
