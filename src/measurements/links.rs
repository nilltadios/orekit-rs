//! Measurements between two satellites.
use super::partials::{self, Moment, Orbit, Unknowns};
use super::passage::{rounded, End};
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

/// The ends of the ways of a signal, the first one first, of which there are `count`, and when the other satellite sent or returned it.
pub(super) struct Traced { pub ends: [End; 3], pub count: usize, pub turn: Epoch }

impl Traced {
    /// Of a signal that the other satellite sent, or that it returned if there is also a date before.
    fn new([local, remote]: [&Satellite; 2], start: Option<Epoch>, turn: Epoch, arrival: Epoch) -> Option<Self> {
        let at = |s: &Satellite, date: Epoch| Some(End::of(&s.after(date.since(s.date))?));
        let (there, back) = (at(remote, turn)?, at(local, arrival)?);
        Some(match start { Some(start) => Self { ends: [at(local, start)?, there, back], count: 3, turn }, None => Self { ends: [there, back, back], count: 2, turn } })
    }

    fn one_way([a, b]: [End; 2]) -> Self { Self { ends: [a, b, b], count: 2, turn: a.date } }
}

/// The measurement that the first satellite should make at `date`, by its clock. `None` if an orbit cannot be followed.
pub fn measure_link(kind: Link, satellites: [&Satellite; 2], date: Epoch) -> Option<f64> { Some(trace(kind, satellites, date)?.0) }

pub(super) fn trace(kind: Link, satellites: [&Satellite; 2], date: Epoch) -> Option<(f64, Traced)> {
    let [local, remote] = satellites;
    let ahead = local.clock.offset(date)?;
    let arrival = date.shifted(-ahead);
    let signal = Signal { satellite: remote, date: arrival, receiver: local.at(arrival)?.0 };
    Some(match kind {
        Link::Range { two_way: false } => {
            let time = signal.first()?;
            let sent = arrival.shifted(-time);
            ((time + ahead - remote.clock.offset(remote.stamp(sent))?) * C, Traced::new(satellites, None, sent, arrival)?)
        }
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(arrival, None, false, |d| local.at(d).map(|s| s.0))?;
            let turn = arrival.shifted(-down);
            ((up + down) / 2.0 * C, Traced::new(satellites, Some(turn.shifted(-up)), turn, arrival)?)
        }
        Link::OneWay(kind) => {
            let way = oneway::way_between(local, date, &remote.clock, |d| remote.at(d))?;
            let ends = way.ends();
            (kind.value(way, kind.ambiguity()), Traced::one_way(ends))
        }
    })
}

/// The same, followed by its derivatives with respect to the position and velocity of the first satellite and then of the other.
pub fn measure_link_with_derivatives(kind: Link, satellites: [&Satellite; 2], date: Epoch) -> Option<[f64; 13]> { Some(estimate::<12>(kind, satellites, date, Unknowns::NONE)?.0.row()) }

/// The same with derivatives also for those of the three clock terms of the first satellite, the three of the other and the ambiguity whose bits are set in `chosen`, the lowest first; the others stay zero.
pub fn measure_link_with_parameters(kind: Link, satellites: [&Satellite; 2], date: Epoch, chosen: u32) -> Option<[f64; 20]> { Some(estimate::<19>(kind, satellites, date, Unknowns::bits(12, chosen))?.0.row()) }

pub(super) fn estimate<const N: usize>(kind: Link, satellites: [&Satellite; 2], date: Epoch, unknowns: Unknowns) -> Option<(Gradient<N>, Traced)> {
    let measured = Moment::still(date);
    let clocks = [0, 1].map(|i| unknowns.clock(3 * i, &satellites[i].clock));
    let ahead = clocks[0].offset(measured)?;
    let date = measured.later(-ahead);
    let (local, remote) = (Orbit::<N>::of(satellites[0], 0), Orbit::of(satellites[1], 6));
    let signal = partials::Signal { orbit: remote, date, receiver: local.at(date)?.p };
    Some(match kind {
        Link::Range { two_way: false } => {
            let time = signal.first()?;
            let sent = date.date.shifted(-time.v);
            ((time + ahead - clocks[1].offset(Moment::still(satellites[1].stamp(sent)))?) * C, Traced::new(satellites, None, sent, date.date)?)
        }
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, |d| local.position(d))?;
            let turn = date.date.shifted(-down.v);
            let mut traced = Traced::new(satellites, Some(turn.shifted(-up.v)), turn, date.date)?;
            traced.ends[2] = rounded(satellites[0], date.date)?;
            ((up + down) * (0.5 * C), traced)
        }
        Link::OneWay(kind) => {
            let way = oneway::way_with_derivatives(Orbit::whole(satellites[0], 0), measured, clocks, |d| remote.position(d), |d| remote.at(d).map(|o| (o.p, o.v)))?;
            let ends = way.ends();
            (kind.value(way, unknowns.number(6, kind.ambiguity())), Traced::one_way(ends))
        }
    })
}
