//! The phase that turns with the antennas, of which a correction has to remember the last angle.
use super::super::oneway::wind_up;
use super::super::passage::{Case, End};
use super::super::Satellite;
use super::ends::mount;
use crate::lof::Lof;
use crate::math::fast::TWO_PI;
use crate::math::{Rotation, Vector3};
use std::sync::atomic::{AtomicU64, Ordering};

/// The two dipoles of an antenna, in axes that `turn` leads to from the local ones, or from GCRF. A station has the axes east, north and up instead.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dipoles { pub pair: [Vector3; 2], pub local: Option<Lof>, pub turn: Rotation }

impl Dipoles {
    /// As Orekit has them at all stations: to the east and to the north.
    pub const STATION: Self = Self { pair: [Vector3::PLUS_I, Vector3::PLUS_J], local: None, turn: Rotation::IDENTITY };

    /// In GCRF, `steps` after a given state.
    fn at(&self, given: &Satellite, steps: &[f64]) -> Option<[Vector3; 2]> { Some(self.turned(mount(given, self.local, self.turn, steps.iter().copied())?.rotation)) }

    fn turned(&self, axes: Rotation) -> [Vector3; 2] { self.pair.map(|d| axes.apply(d)) }
}

/// How much the antennas of the satellite that is looked for and of the other end turn the phase of the signals between them. Whole turns count: each angle is the nearest one to the last, so every pair of antennas needs one of these for itself, which sees its
/// measurements in the order of time. In an estimation it goes on from the last angle of one iteration to the next one, as in Orekit; so results that have to be the same again need a new one.
#[derive(Debug)]
pub struct WindUp { own: Dipoles, other: Dipoles, last: AtomicU64 }

impl WindUp {
    pub fn new(own: Dipoles, other: Dipoles) -> Self { Self { own, other, last: AtomicU64::new(0) } }

    /// The last angle (rad), zero at first.
    pub fn angle(&self) -> f64 { f64::from_bits(self.last.load(Ordering::Relaxed)) }

    /// Goes on from this angle (rad).
    pub fn set_angle(&self, angle: f64) { self.last.store(angle.to_bits(), Ordering::Relaxed); }

    /// Cycles that a signal between these `ends`, the first one first, has more by the dipoles there.
    fn cycles(&self, ends: &[End], dipoles: [[Vector3; 2]; 2]) -> f64 {
        self.set_angle(wind_up([ends[0].position, ends[1].position], dipoles, self.angle()));
        self.angle() / TWO_PI
    }

    /// Of the phase of a satellite at a station.
    pub(super) fn at_station(&self, case: &Case) -> Option<f64> {
        let (ends, passage) = (case.ends()?.0, case.passage);
        // Orekit corrects this date a second time for the clock
        let station = case.observer.at_rest_in_sky(case.earth, case.observer.clock.correct(passage.dates[1])?);
        Some(self.cycles(&ends, [self.own.at(case.satellite, &passage.steps[..1])?, self.other.turned(station.rotation)]))
    }

    /// Of a signal from the `other` satellite at the `own` one, which are turned as they are in these states.
    pub(super) fn between(&self, ends: &[End], own: &Satellite, other: &Satellite) -> Option<f64> { Some(self.cycles(ends, [self.other.at(other, &[])?, self.own.at(own, &[])?])) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::Epoch;

    #[test]
    fn whole_turns_count() {
        let end = |z: f64| End::new(Epoch::J2000, (Vector3::new(0.0, 0.0, z), Vector3::ZERO));
        let (ends, still) = ([end(1.0), end(0.0)], [Vector3::PLUS_I, -Vector3::PLUS_J]);
        let w = WindUp::new(Dipoles::STATION, Dipoles::STATION);
        assert_eq!(w.angle().to_bits(), 0);
        let at = |angle: f64| { let (s, c) = angle.sin_cos(); w.cycles(&ends, [still, [Vector3::new(c, s, 0.0), Vector3::new(-s, c, 0.0)]]) };
        let first = at(0.0);
        for i in 1..=30 { at(0.5 * i as f64); }
        assert!(((at(15.0) - first).abs() * TWO_PI - 15.0).abs() < 1e-12);
        w.set_angle(0.0);
        assert!(at(15.0).abs() <= 0.5);
    }
}
