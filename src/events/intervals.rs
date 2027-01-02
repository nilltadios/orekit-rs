//! Intervals between checks that fit what is looked for (`propagation.events.intervals`).
use crate::errors::{Error, Orekit};
use super::{Interval, Lookout, Scene, Station};
use crate::frames::Tree;
use crate::propagator::{State};
use crate::math::fast;
use crate::time::Epoch;
use std::f64::consts::{PI, TAU};

/// The longest interval when only dates are looked for (s).
pub const LONGEST: f64 = 1.0e10;
/// Between these elevations (rad), -5 and 15 degrees, a station usually checks finely.
pub fn switches() -> [f64; 2] { [fast::to_radians(-5.0), fast::to_radians(15.0)] }

/// The shortest time between two different dates (s), but at most [`LONGEST`] (`getMinGap`).
pub fn shortest_gap(dates: &[Epoch]) -> f64 {
    let from = |a: Epoch| dates.iter().filter(move |&&b| b != a).map(move |b| b.since(a).abs());
    dates.iter().fold(LONGEST, |gap, &a| fast::min(gap, from(a).fold(f64::INFINITY, f64::min)))
}

/// Time since the latest periapsis, given the mean anomaly (rad) and the mean motion (rad/s); in the half of the orbit before the next one it is still counted from there.
pub fn since_periapsis(mean_anomaly: f64, mean_motion: f64) -> f64 { fast::normalize_angle(mean_anomaly, PI) / mean_motion }
/// The same for the latest apoapsis.
pub fn since_apoapsis(mean_anomaly: f64, mean_motion: f64) -> f64 { (fast::normalize_angle(mean_anomaly, TAU) - PI) / mean_motion }

impl Interval {
    /// The interval that a detector would have at this state of a propagator, for tests and for detectors of one's own.
    pub fn at_state(&self, scene: &Scene, tree: &Tree, state: &State, forward: bool) -> Result<f64, Error> {
        let own = tree.for_events(state.frame).ok_or_else(|| Error::refused("intervals look at states in GCRF, TEME or the frame of a body only"))?;
        let lookout = Lookout::new(scene, &[], own, true, forward)?;
        let limit = lookout.look(state, |view| self.at(view, forward));
        // near the horizon of a station nobody asks for the orbit
        match lookout.why() {
            Some(why) => Err(why),
            None if limit.is_nan() && state.orbit().is_none() => Err(Orekit::UndefinedOrbit.into()),
            None => Ok(limit),
        }
    }

    /// Always half of the shortest time between two of these dates (`getDatesDetectionConstantInterval`).
    pub fn half_gap(dates: &[Epoch]) -> Self { Self::Constant(if dates.len() < 2 { LONGEST } else { shortest_gap(dates) * 0.5 }) }

    /// Just past the next of these dates, which can come in any order (`getDatesDetectionInterval`).
    pub fn next_of(dates: &[Epoch]) -> Self {
        if dates.len() < 2 { return Self::Constant(LONGEST); }
        let mut sorted = dates.to_vec();
        sorted.sort();
        sorted.dedup();
        Self::Dates { gap: shortest_gap(dates), dates: sorted }
    }

    /// For what happens near the horizon of a station, with the usual [`switches`].
    pub fn near_horizon(station: Station, fine: f64) -> Self {
        let [lower, upper] = switches();
        Self::Elevation { station, lower, upper, fine }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaps() {
        let at = |s: f64| Epoch::J2000.shifted(s);
        assert_eq!(shortest_gap(&[at(50.0), at(0.0), at(50.0), at(20.0)]), 20.0);
        assert_eq!(shortest_gap(&[at(1.0), at(1.0)]), LONGEST);
        assert!(matches!(Interval::half_gap(&[at(0.0), at(30.0)]), Interval::Constant(x) if x == 15.0));
        let Interval::Dates { dates, gap } = Interval::next_of(&[at(50.0), at(0.0), at(50.0)]) else { panic!() };
        assert_eq!((dates, gap), (vec![at(0.0), at(50.0)], 50.0));
    }
}
