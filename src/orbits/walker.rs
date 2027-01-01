//! Constellations of satellites on circular orbits spread evenly around the Earth, as `WalkerConstellation` builds them.
use super::{cartesian, Elements};
use crate::errors::{Error, Orekit};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::PI;

/// Whether the ascending nodes are spread over the whole circle or over half of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pattern { Delta, Star }

/// `total` satellites in `planes` planes, with a `phasing` between neighboring planes in units of a turn divided by `total`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Walker { total: i32, planes: i32, phasing: i32, pattern: Pattern }

/// A place in the constellation; the number of the satellite in its plane need not be whole, for example for spares.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Slot { pub satellite: f64, pub plane: i32 }

/// Position and velocity.
pub type State = [Vector3; 2];

impl Walker {
    /// The satellites must be shared out evenly.
    pub fn new(total: i32, planes: i32, phasing: i32, pattern: Pattern) -> Result<Self, Error> {
        // Java divides by zero, and makes constellations without satellites
        if planes == 0 { return Err(Error::unchecked("a constellation without planes")); }
        if total % planes != 0 { return Err(Error::new(Orekit::WalkerInconsistentPlanes, [planes.into(), total.into()])); }
        if total <= 0 || planes < 0 { return Err(Error::refused("a constellation with less than one satellite")); }
        Ok(Self { total, planes, phasing, pattern })
    }

    /// All whole slots, plane by plane.
    pub fn slots(&self) -> impl Iterator<Item = Slot> + use<> {
        let each = self.total / self.planes;
        (0..self.planes).flat_map(move |plane| (0..each).map(move |s| Slot { plane, satellite: f64::from(s) }))
    }

    /// The orbit in another slot at the same date, with its position and velocity. Orekit does not
    /// compute that of the first of the slots built around a reference, which is the reference itself.
    pub fn orbit<E: Elements>(&self, known: Slot, orbit: &E, mu: f64, slot: Slot) -> Result<(E, State), Error> {
        let shifted = orbit.shifted(mu, self.delay(known, slot, orbit.elements()[0], mu));
        let place = shifted.position_velocity(mu);
        // a hyperbola has no period, so that its satellites are infinitely far apart
        if place.0.x.is_nan() { return Err(E::unsolved()); }
        let [p, v] = self.turned(known, slot, place);
        E::converted(p, v, mu)
    }

    /// The same for an orbit given by a position and velocity.
    pub fn state(&self, known: Slot, [p, v]: State, mu: f64, slot: Slot) -> Result<State, Error> {
        let r = p.norm();
        let a = r / (2.0 - r * v.norm_sq() / mu);
        Ok(self.turned(known, slot, cartesian::shifted(p, v, mu, self.delay(known, slot, a, mu))?))
    }

    /// Time by which a satellite is ahead in its plane.
    fn delay(&self, from: Slot, to: Slot, a: f64, mu: f64) -> f64 {
        let period = if a > 0.0 { 2.0 * PI * a * (a / mu).sqrt() } else { f64::INFINITY };
        let planes = to.plane.wrapping_sub(from.plane);
        (f64::from(planes.wrapping_mul(self.phasing)) + (to.satellite - from.satellite) * f64::from(self.planes)) * period / f64::from(self.total)
    }

    fn turned(&self, from: Slot, to: Slot, (p, v): (Vector3, Vector3)) -> State {
        let spread = match self.pattern { Pattern::Delta => 2.0 * PI, Pattern::Star => PI };
        let turn = spread * f64::from(to.plane.wrapping_sub(from.plane)) / f64::from(self.planes);
        let r = Rotation::from_axis_angle(Vector3::PLUS_K, turn, Convention::VectorOperator);
        [r.apply(p), r.apply(v)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn satellites_are_spread_evenly() {
        assert!(Walker::new(24, 5, 1, Pattern::Delta).is_err());
        let walker = Walker::new(24, 3, 1, Pattern::Delta).unwrap();
        assert_eq!(walker.slots().count(), 24);
        let (r, mu) = (2.96e7, 3.986004418e14f64);
        let first = Slot { satellite: 0.0, plane: 0 };
        let state = [Vector3::new(r, 0.0, 0.0), Vector3::new(0.0, 0.6, 0.8).scale((mu / r).sqrt())];
        let angle = |satellite, plane| walker.state(first, state, mu, Slot { satellite, plane }).unwrap()[0].angle(state[0]);
        assert!((angle(1.0, 0) - PI / 4.0).abs() < 1e-9 && (angle(4.0, 0) - PI).abs() < 1e-7);
        // the next plane is a third of a turn away, with a satellite 15 degrees further
        let ahead = walker.state(first, state, mu, Slot { satellite: 0.0, plane: 1 }).unwrap()[0];
        assert!((ahead.z / r - 0.8 * (PI / 12.0).sin()).abs() < 1e-9);
    }
}
