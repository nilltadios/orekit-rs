//! Attraction of the tides, as changes of the gravity field (chapter 6 of the IERS conventions).
//!
//! Orekit's `SolidTides` and `OceanTides` interpolate these changes between cached dates, with a memory of earlier
//! calls. Here they are always computed for the exact date, as Orekit does when asked for fewer than two points.
mod ocean;
mod solid;
mod tables;
mod waves;
pub use ocean::OceanTides;
pub use solid::{Love, SolidTides};
pub use waves::{read_amplitudes, Load, Waves};
pub(crate) use waves::NoWaves;

use crate::bodies::{Body, BodyFrame, Center, Ephemeris, Moment};
use crate::frames::poisson::{polynomial, Arguments};
use crate::frames::{Conventions, Earth, EopValues};
use crate::math::fast::TWO_PI;
use crate::math::{Rotation, Vector3};
use crate::propagation::Gravity;
use crate::time::{Epoch, TimeOffset, JULIAN_YEAR};

/// The tides that act on a satellite.
#[derive(Clone, Copy)]
pub struct Tides<'a> {
    pub earth: &'a Earth,
    /// The ephemeris must have the bodies that raise them.
    pub solid: Option<(&'a SolidTides, &'a Ephemeris)>,
    pub ocean: Option<&'a OceanTides>,
}

/// Coefficients (C, S) at the last date asked for, in the order of `Gravity::terms`.
#[derive(Clone, Debug, Default)]
pub struct TideWork { date: Option<Epoch>, pub solid: [[f64; 2]; SolidTides::TERMS], pub ocean: Vec<[f64; 2]> }

impl Tides<'_> {
    /// Brings `work` to a date, given the Earth orientation at that date. Costs nothing if it is there already, so
    /// `work` must not be shared between different tides.
    pub fn update(&self, date: Epoch, e: &EopValues, to_earth_fixed: Rotation, work: &mut TideWork) {
        if work.date == Some(date) { return; }
        self.bring(date, e, work, |ephemeris, center, moment| to_earth_fixed.apply(match Body::ALL.get(center as usize) {
            Some(&body) => ephemeris.position(body, moment),
            None => ephemeris.position_in(center, BodyFrame::GCRF, moment),
        }));
    }

    /// The same for a frame that is fixed to any body, on which the tides are to act.
    pub fn update_in(&self, frame: BodyFrame, date: Epoch, work: &mut TideWork) {
        if work.date == Some(date) { return; }
        self.bring(date, &self.earth.eop.at(date), work, |ephemeris, center, moment| ephemeris.position_in(center, frame, moment));
    }

    /// The same with the positions of the bodies in the frame that is fixed to the central body.
    pub(crate) fn update_with(&self, date: Epoch, e: &EopValues, work: &mut TideWork, position: impl Fn(Center) -> Vector3) {
        if work.date != Some(date) { self.bring(date, e, work, |_, center, _| position(center)); }
    }

    fn bring(&self, date: Epoch, e: &EopValues, work: &mut TideWork, position: impl Fn(&Ephemeris, Center, Moment) -> Vector3) {
        work.date = Some(date);
        let arguments = |conventions| match conventions {
            Conventions::Iers2010 => Arguments::new(date).with_sidereal_time(date, self.earth.ut1_tai(date, e)),
            other => Arguments::sidereal(other, date, self.earth.ut1_tai(date, e)),
        };
        let solid = self.solid.and_then(|(solid, _)| solid.conventions());
        // both kinds of tides mostly use the same conventions
        let first = arguments(solid.or(self.ocean.map(|o| o.conventions)).unwrap_or(Conventions::Iers2010));
        if let Some((solid, ephemeris)) = self.solid {
            let moment = Moment::new(date);
            let bodies = solid.raised_by.iter().map(|&b| (position(ephemeris, b, moment), ephemeris.gm_of(b)));
            work.solid = solid.coefficients(bodies, &first, date, e);
        }
        if let Some(ocean) = self.ocean {
            let other = solid.filter(|c| *c != ocean.conventions).map(|_| arguments(ocean.conventions));
            ocean.coefficients(other.as_ref().unwrap_or(&first), date, e, &mut work.ocean);
        }
    }

    /// The gravity fields of the solid and ocean tides, with their coefficients at the date of `work`.
    pub fn fields<'a>(&'a self, work: &'a TideWork) -> impl Iterator<Item = (&'a Gravity, &'a [[f64; 2]])> {
        self.solid.iter().map(|(s, _)| (&s.field, &work.solid[..])).chain(self.ocean.iter().map(|o| (&o.field, &work.ocean[..])))
    }
}

const ARC_SECOND: f64 = TWO_PI / 1296000.0;

/// Pole coordinates less those of the mean pole (IERS 2010 conventions, table 7.7), as m1 and m2 (rad).
fn pole_wobble(date: Epoch, e: &EopValues) -> [f64; 2] {
    const F0: f64 = ARC_SECOND / 1000.0;
    const F1: f64 = F0 / JULIAN_YEAR;
    const F2: f64 = F1 / JULIAN_YEAR;
    const F3: f64 = F2 / JULIAN_YEAR;
    /// 2010-01-01T00:00:00 TT.
    const CHANGE: Epoch = Epoch(TimeOffset { seconds: 315_575_967, attos: 816_000_000_000_000_000 });
    let t = date.since(Epoch::J2000);
    let (x, y) = if date <= CHANGE {
        (polynomial(&[55.974 * F0, 1.8243 * F1, 0.18413 * F2, 0.007024 * F3], t),
         polynomial(&[346.346 * F0, 1.7896 * F1, -0.10729 * F2, -0.000908 * F3], t))
    } else {
        (polynomial(&[23.513 * F0, 7.6141 * F1], t), polynomial(&[358.891 * F0, -0.6287 * F1], t))
    };
    [e.x - x, y - e.y]
}
