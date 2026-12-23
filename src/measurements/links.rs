//! Measurements between two satellites.
use super::partials::{self, Moment, Orbit, Unknowns};
use super::oneway::{self, OneWay};
use super::{Satellite, Signal, C};
use crate::math::gradient::Gradient;
use crate::time::Epoch;

/// What the first of two satellites measures of a signal that arrives there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Link {
    /// Distance (m) to where the other satellite sent it, or half the way of a signal that the other one returns.
    Range { two_way: bool },
    /// Something that needs no answer.
    OneWay(OneWay),
}

/// The measurement that the first satellite should make at `date`, by its clock. `None` if an orbit cannot be followed.
pub fn measure_link(kind: Link, [local, remote]: [&Satellite; 2], date: Epoch) -> Option<f64> {
    let ahead = local.clock.offset(date);
    let arrival = date.shifted(-ahead);
    let signal = Signal { satellite: remote, date: arrival, receiver: local.at(arrival)?.0 };
    match kind {
        Link::Range { two_way: false } => {
            let time = signal.first()?;
            Some((time + ahead - remote.clock.offset(remote.stamp(arrival.shifted(-time)))) * C)
        }
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(arrival, None, false, |d| local.at(d).map(|s| s.0))?;
            Some((up + down) / 2.0 * C)
        }
        Link::OneWay(kind) => Some(kind.value(oneway::way(local, date, &remote.clock, |d| remote.at(d))?, kind.ambiguity())),
    }
}

/// The same, followed by its derivatives with respect to the position and velocity of the first satellite and then of the other.
pub fn measure_link_with_derivatives(kind: Link, satellites: [&Satellite; 2], date: Epoch) -> Option<[f64; 13]> { Some(estimate::<12>(kind, satellites, date, 0)?.row()) }

/// The same with derivatives also for those of the three clock terms of the first satellite, the three of the other and the ambiguity whose bits are set in `chosen`, the lowest first; the others stay zero.
pub fn measure_link_with_parameters(kind: Link, satellites: [&Satellite; 2], date: Epoch, chosen: u32) -> Option<[f64; 20]> { Some(estimate::<19>(kind, satellites, date, chosen)?.row()) }

fn estimate<const N: usize>(kind: Link, satellites: [&Satellite; 2], date: Epoch, chosen: u32) -> Option<Gradient<N>> {
    let measured = Moment::still(date);
    let unknowns = Unknowns { first: 12, chosen };
    let clocks = [0, 1].map(|i| unknowns.clock(3 * i, &satellites[i].clock));
    let ahead = clocks[0].offset(measured);
    let date = measured.later(-ahead);
    let (local, remote) = (Orbit::<N>::of(satellites[0], 0), Orbit::of(satellites[1], 6));
    let signal = partials::Signal { orbit: remote, date, receiver: local.at(date)?.p };
    Some(match kind {
        Link::Range { two_way: false } => {
            let time = signal.first()?;
            let sent = Moment::still(satellites[1].stamp(date.date.shifted(-time.v)));
            (time + ahead - clocks[1].offset(sent)) * C
        }
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, |d| local.position(d))?;
            (up + down) * (0.5 * C)
        }
        Link::OneWay(kind) => {
            let way = oneway::way_with_derivatives(Orbit::whole(satellites[0], 0), measured, clocks, |d| remote.position(d), |d| remote.at(d).map(|o| (o.p, o.v)))?;
            kind.value(way, unknowns.number(6, kind.ambiguity()))
        }
    })
}
