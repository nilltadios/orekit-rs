//! Times when satellites rise and set, enter and leave the Earth's shadow, or cross a plane, for motion on two-line
//! elements or Keplerian orbits. Results are those of Orekit's `ElevationDetector` (constant minimum, no refraction),
//! `EclipseDetector` and `NodeDetector`, with handlers that let the propagation continue.
//!
//! This is a front for the most common [`crate::events`].
use crate::attitude::Attitude;
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{self, Change, Detector, Frame, Interval, Measure, Object, Response, Scene};
use crate::frames::{Earth, NutationGrid, TemeGrid};
use crate::ground::Station;
use crate::math::Rotation;
use crate::propagation::sunlight::SUN_RADIUS;
use crate::time::Epoch;

pub use crate::events::Fleet;

/// Frames whose xy plane can be crossed; `Own` is the one the satellites move in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plane { Own, Gcrf, Itrf }

/// A function whose sign changes are wanted.
#[derive(Clone, Copy, Debug)]
pub enum Target {
    /// Elevation above a station, less a minimum (rad).
    Elevation(Station, f64),
    /// Negative in full shadow; the number is a margin (rad).
    Umbra(f64),
    /// Negative in partial or full shadow.
    Penumbra(f64),
    /// Distance from a plane.
    Node(Plane),
}

#[derive(Clone, Copy, Debug)]
pub struct Watch {
    pub target: Target,
    /// Longest interval between checks (s): a shorter pass may be missed.
    pub max_check: f64,
    /// Accuracy of the time (s).
    pub threshold: f64,
    pub max_calls: u32,
}

pub struct Search<'a> {
    pub fleet: Fleet<'a>,
    pub watches: &'a [Watch],
    pub earth: &'a Earth,
    /// Speed up the frames; `None` for results bit-identical to Orekit's exact frames.
    pub grids: Option<&'a (NutationGrid, TemeGrid)>,
    pub ellipsoid: Ellipsoid,
    /// Needed for shadows.
    pub ephemeris: Option<&'a Ephemeris>,
    /// The search runs backward if `to` is before `from`.
    pub from: Epoch,
    pub to: Epoch,
    /// Watch everything during one propagation per satellite, as if all detectors were added to one propagator; else
    /// use one propagation per satellite and watch. As in Orekit, times then differ within the threshold, and an event
    /// of one watch can reveal a short excursion of another that its own checks step over.
    pub together: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found { pub satellite: usize, pub watch: usize, pub date: Epoch, pub increasing: bool }

/// A propagation that could not be completed; `watch` is the first one it was for, `date` where it broke down.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Failed { pub satellite: usize, pub watch: usize, pub date: Epoch }

impl Watch {
    fn detector(&self, earth: Ellipsoid) -> Detector {
        let shadow = |umbra, margin| Measure::Eclipse { light: Object::Body(Body::Sun), radius: SUN_RADIUS, by: Frame::Itrf, body: earth, umbra, margin };
        let measure = match self.target {
            Target::Elevation(station, minimum) => Measure::Elevation { station, minimum, air: None },
            Target::Umbra(margin) => shadow(true, margin),
            Target::Penumbra(margin) => shadow(false, margin),
            Target::Node(plane) => Measure::Node(match plane { Plane::Own => Frame::Own, Plane::Gcrf => Frame::Gcrf, Plane::Itrf => Frame::Itrf }),
        };
        Detector { measure, interval: Interval::Constant(self.max_check), threshold: self.threshold, max_calls: self.max_calls, response: Response::Continue }
    }
}

impl Search<'_> {
    /// Finds all events, sorted by satellite and, unless they are searched together, by watch. Within that they are in
    /// the order of the search; the order of events at the same instant is not specified.
    pub fn run(&self, threads: usize) -> (Vec<Found>, Vec<Failed>) {
        let &Self { fleet, earth, grids, ellipsoid, ephemeris, from, to, together, .. } = self;
        let detectors: Vec<Detector> = self.watches.iter().map(|w| w.detector(ellipsoid)).collect();
        let scene = Scene { earth, grids, ellipsoid, ephemeris, others: Fleet::NONE, attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
        // none of these detectors is refused
        let (found, failed) = events::Search { fleet, detectors: &detectors, scene, from, to, together }.run(threads).unwrap_or_default();
        (found.iter().map(|f| Found { satellite: f.satellite, watch: f.detector, date: f.date, increasing: f.change == Change::Increasing }).collect(),
            failed.iter().map(|f| Failed { satellite: f.satellite, watch: f.detector, date: f.date }).collect())
    }
}

/// The comparison with Orekit goes past this file, straight to the detectors.
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn watches_become_the_detectors_that_are_compared_with_orekit() {
        let earth = Ellipsoid::WGS84;
        let station = Station::new(&earth, 0.84, 0.2, 600.0);
        let shadow = |umbra, margin| Measure::Eclipse { light: Object::Body(Body::Sun), radius: 6.957e8, by: Frame::Itrf, body: earth, umbra, margin };
        for (target, measure) in [(Target::Elevation(station, 0.09), Measure::Elevation { station, minimum: 0.09, air: None }), (Target::Umbra(0.01), shadow(true, 0.01)),
            (Target::Penumbra(0.02), shadow(false, 0.02)), (Target::Node(Plane::Own), Measure::Node(Frame::Own)), (Target::Node(Plane::Gcrf), Measure::Node(Frame::Gcrf)),
            (Target::Node(Plane::Itrf), Measure::Node(Frame::Itrf))] {
            let found = Watch { target, max_check: 600.0, threshold: 1e-9, max_calls: 99 }.detector(earth);
            let wanted = Detector { measure, interval: Interval::Constant(600.0), threshold: 1e-9, max_calls: 99, response: Response::Continue };
            assert_eq!(format!("{found:?}"), format!("{wanted:?}"));
        }
    }
}
