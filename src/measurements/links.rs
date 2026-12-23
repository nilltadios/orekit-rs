//! Measurements between two satellites.
use super::partials::{self, Moment, Orbit};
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

/// The measurement that the first satellite should make at `date`. `None` if an orbit cannot be followed.
pub fn measure_link(kind: Link, [local, remote]: [&Satellite; 2], date: Epoch) -> Option<f64> {
    let signal = Signal { satellite: remote, date, receiver: local.at(date)?.0 };
    match kind {
        Link::Range { two_way: false } => Some(signal.first()? * C),
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, false, |d| local.at(d).map(|s| s.0))?;
            Some((up + down) / 2.0 * C)
        }
        Link::OneWay(kind) => {
            let (time, sender, receiver) = oneway::way(local, date, |d| remote.at(d))?;
            Some(kind.value(time, sender, receiver))
        }
    }
}

/// The same, followed by its derivatives with respect to the position and velocity of the first satellite and then of the other.
pub fn measure_link_with_derivatives(kind: Link, [local, remote]: [&Satellite; 2], date: Epoch) -> Option<[f64; 13]> {
    let date = Moment::still(date);
    let whole = Orbit::whole(local, 0);
    let (local, remote) = (Orbit::<12>::of(local, 0), Orbit::of(remote, 6));
    let signal = partials::Signal { orbit: remote, date, receiver: local.at(date)?.p };
    let Gradient { v, d } = match kind {
        Link::Range { two_way: false } => signal.first()? * C,
        Link::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, |d| local.position(d))?;
            (up + down) * (0.5 * C)
        }
        Link::OneWay(kind) => {
            let (time, sender, receiver) = oneway::way_with_derivatives(whole, date, |d| remote.position(d), |d| remote.at(d).map(|o| (o.p, o.v)))?;
            kind.value(time, sender, receiver)
        }
    };
    let mut all = [v; 13];
    all[1..].copy_from_slice(&d);
    Some(all)
}
