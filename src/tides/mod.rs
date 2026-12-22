//! Attraction of the tides, as changes of the gravity field (IERS 2010 conventions, chapter 6).
//!
//! Orekit's `SolidTides` and `OceanTides` interpolate these changes between cached dates, with a memory of earlier
//! calls. Here they are always computed for the exact date, as Orekit does when asked for fewer than two points.
mod ocean;
mod solid;
mod tables;
mod waves;
pub use ocean::OceanTides;
pub use solid::SolidTides;
pub use waves::{read_amplitudes, Load, Waves};

use crate::bodies::{Body, Ephemeris, Moment};
use crate::frames::poisson::{polynomial, Arguments};
use crate::frames::{Earth, EopValues};
use crate::math::fast::TWO_PI;
use crate::math::{Rotation, Vector3};
use crate::propagation::GravityWork;
use crate::time::{Epoch, TimeOffset, JULIAN_YEAR};

/// The tides that act on a satellite.
#[derive(Clone, Copy)]
pub struct Tides<'a> {
    pub earth: &'a Earth,
    /// The ephemeris must have the Sun and the Moon.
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
        work.date = Some(date);
        let arguments = Arguments::new(date).with_sidereal_time(date, self.earth.ut1_tai(date, e));
        let wobble = pole_wobble(date, e);
        if let Some((solid, ephemeris)) = self.solid {
            let moment = Moment::new(date);
            let bodies = [Body::Sun, Body::Moon].map(|b| (to_earth_fixed.apply(ephemeris.position(b, moment)), ephemeris.gm(b)));
            work.solid = solid.coefficients(&bodies, &arguments, wobble);
        }
        if let Some(ocean) = self.ocean { ocean.coefficients(&arguments, wobble, &mut work.ocean); }
    }

    /// Accelerations due to solid and ocean tides, zero for those left out, at a GCRF position.
    pub fn accelerations(&self, date: Epoch, p: Vector3, e: &EopValues, to_earth_fixed: Rotation, work: &mut TideWork, gravity: &mut GravityWork) -> [Vector3; 2] {
        self.update(date, e, to_earth_fixed, work);
        let fixed = to_earth_fixed.apply(p);
        [self.solid.map(|(s, _)| (&s.field, &work.solid[..])), self.ocean.map(|o| (&o.field, &work.ocean[..]))]
            .map(|f| f.map_or(Vector3::ZERO, |(field, cs)| to_earth_fixed.apply_inverse(field.acceleration_with(cs, fixed, gravity))))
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
