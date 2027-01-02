//! The sets of variables that can be integrated.
use super::State;
use crate::math::matrix::{Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Keplerian, Response};
use std::ops::Add;

/// What describes the orbit during integration: Cartesian coordinates, or orbital elements with a kind of angle, in the
/// order of `Elements::elements`. The mass follows as the seventh value in every case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Variables { #[default] Cartesian, Keplerian(Anomaly), Circular(Anomaly), Equinoctial(Anomaly) }

impl Variables {
    /// `set`: 0 Cartesian, 1 Keplerian, 2 circular, 3 equinoctial.
    pub fn from_ids(set: i32, angle: i32) -> Option<Self> {
        if set == 0 { return Some(Self::Cartesian); }
        let kind = Anomaly::from_id(angle)?;
        Some(match set { 1 => Self::Keplerian(kind), 2 => Self::Circular(kind), 3 => Self::Equinoctial(kind), _ => return None })
    }

    /// Whether a position needs the solution of Kepler's equation, which Orekit does not find for what is no number.
    pub(crate) fn solved(self) -> bool { matches!(self, Self::Keplerian(Anomaly::Mean) | Self::Circular(Anomaly::Mean) | Self::Equinoctial(Anomaly::Mean)) }

    /// Converts a Cartesian state, as Orekit does when a propagation starts from a `CartesianOrbit`; `None` if these
    /// variables cannot describe it.
    pub fn from_cartesian(self, s: &State, mu: f64) -> Option<State> {
        fn elements<E: Elements>(s: &State, mu: f64, kind: Anomaly) -> Option<State> {
            let [a, b, c, d, e, f] = E::from_cartesian_orbit(Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]), mu, kind)?.elements();
            Some([a, b, c, d, e, f, s[6]])
        }
        match self {
            Self::Cartesian => Some(*s),
            Self::Keplerian(kind) => elements::<Keplerian>(s, mu, kind),
            Self::Circular(kind) => elements::<Circular>(s, mu, kind),
            Self::Equinoctial(kind) => elements::<Equinoctial>(s, mu, kind),
        }
    }

    /// How far the eccentricity is from where these variables describe no orbit.
    pub(super) fn margin(self, y: &State) -> f64 {
        match self {
            Self::Cartesian => f64::INFINITY,
            Self::Keplerian(_) => y[1].min((1.0 - y[1]).abs()),
            Self::Circular(_) | Self::Equinoctial(_) => 1.0 - (y[1] * y[1] + y[2] * y[2]),
        }
    }

    /// Converts back to a Cartesian state; `None` where Orekit refuses the elements.
    pub fn to_cartesian(self, y: &State, mu: f64) -> Option<State> {
        let (p, v) = match self {
            Self::Cartesian => return Some(*y),
            Self::Keplerian(kind) => accepted::<Keplerian>(y, kind)?.position_velocity(mu),
            Self::Circular(kind) => accepted::<Circular>(y, kind)?.position_velocity(mu),
            Self::Equinoctial(kind) => accepted::<Equinoctial>(y, kind)?.position_velocity(mu),
        };
        Some([p.x, p.y, p.z, v.x, v.y, v.z, y[6]])
    }

    /// Derivatives of the variables with respect to Cartesian coordinates, one row for each variable, at the values `y`.
    pub fn jacobian(self, y: &State, mu: f64) -> Option<Matrix6> {
        fn of<E: Elements>(y: &State, mu: f64, kind: Anomaly) -> Option<Matrix6> {
            let k = accepted::<E>(y, kind)?;
            let (p, v) = k.position_velocity(mu);
            Some(k.jacobian(kind, mu, p, v).matrix())
        }
        match self {
            Self::Cartesian => Some(IDENTITY),
            Self::Keplerian(kind) => of::<Keplerian>(y, mu, kind),
            Self::Circular(kind) => of::<Circular>(y, mu, kind),
            Self::Equinoctial(kind) => of::<Equinoctial>(y, mu, kind),
        }
    }

    /// The same at a position and velocity, as Orekit computes it from a `CartesianOrbit`.
    pub fn jacobian_from_cartesian(self, p: Vector3, v: Vector3, mu: f64) -> Option<Matrix6> {
        Some(match self {
            Self::Cartesian => return Some(IDENTITY),
            Self::Keplerian(kind) => Keplerian::jacobian_from_cartesian_orbit(p, v, mu, kind)?,
            Self::Circular(kind) => Circular::jacobian_from_cartesian_orbit(p, v, mu, kind)?,
            Self::Equinoctial(kind) => Equinoctial::jacobian_from_cartesian_orbit(p, v, mu, kind)?,
        }.matrix())
    }

    /// How the elements respond to accelerations; `None` for Cartesian variables or refused elements.
    pub(super) fn response(self, y: &State, mu: f64) -> Option<Response> {
        Some(match self {
            Self::Cartesian => return None,
            Self::Keplerian(kind) => accepted::<Keplerian>(y, kind)?.response(mu),
            Self::Circular(kind) => accepted::<Circular>(y, kind)?.response(mu),
            Self::Equinoctial(kind) => accepted::<Equinoctial>(y, kind)?.response(mu),
        })
    }
}

fn accepted<E: Elements>(y: &State, kind: Anomaly) -> Option<E> {
    let k = E::new([y[0], y[1], y[2], y[3], y[4], y[5]], kind);
    (!k.refused()).then_some(k)
}

/// Rates of the elements, to which accelerations are added one at a time: adding the accelerations first would round
/// differently.
pub(super) struct Rates<'a> { pub partials: &'a [Vector3; 6], pub sum: [f64; 6] }

impl Add<Vector3> for Rates<'_> {
    type Output = Self;
    fn add(mut self, a: Vector3) -> Self {
        for (sum, d) in self.sum.iter_mut().zip(self.partials) { *sum += d.x * a.x + d.y * a.y + d.z * a.z; }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Orekit has no rate of the argument for a negative semi-major axis, and cannot move a circular orbit then unless it keeps the mean one.
    #[test]
    fn circular_orbit_with_negative_axis_cannot_move() {
        let bits = [0xc2bb6586aace8637, 0xbfef366e2f49e848, 0x3fcc2f1e1861ad3b, 0x3ff921f418180baf, 0x40081a56cfa0a6f0, 0xc021af671b4acfe4].map(f64::from_bits);
        let shifted = |kind, a| crate::orbits::Orbit::new(Variables::Circular(kind), [a, bits[1], bits[2], bits[3], bits[4], bits[5]], 3.986004415e14).unwrap().shifted(-0.001);
        for kind in [Anomaly::True, Anomaly::Eccentric] { assert!(shifted(kind, bits[0]).is_none() && shifted(kind, -bits[0]).is_some()); }
    }

    /// A motion along a straight line has no momentum, and Orekit then gives no derivatives of equinoctial elements.
    #[test]
    fn no_derivatives_along_a_straight_line() {
        let (mu, kind, mut lines) = (3.986004415e14, Variables::Equinoctial(Anomaly::Mean), [0; 2]);
        for i in 0..4000 {
            let turn = 0.37 * f64::from(i);
            let (p, aside) = (Vector3::new(1.2e7 * turn.cos(), 1.1e7 * turn.sin(), 2.7e7), Vector3::new(turn.sin(), 0.5, turn.cos()));
            let v = p.scale(-2.3e-5) + aside.scale(1e-10);
            let Some(k) = Equinoctial::from_cartesian_orbit(p, v, mu, Anomaly::True) else { continue };
            let (q, w) = k.position_velocity(mu);
            let straight = q.cross(w) == Vector3::ZERO;
            lines[0] += usize::from(straight);
            assert_eq!(kind.jacobian_from_cartesian(p, v, mu).is_none(), straight, "{i}");
            let Some(orbit) = crate::orbits::Orbit::new(Variables::Cartesian, [p.x, p.y, p.z, v.x, v.y, v.z], mu).and_then(|o| o.convert(Variables::Equinoctial(Anomaly::True))) else { continue };
            let straight = orbit.position.cross(orbit.velocity) == Vector3::ZERO;
            lines[1] += usize::from(straight);
            assert_eq!(orbit.jacobian(kind).is_none(), straight, "{i}");
        }
        assert!(lines.iter().all(|&n| n > 10), "{lines:?}");
    }

    #[test]
    fn how_far_an_orbit_is_from_a_limit() {
        let y = [7e6, 0.3, 0.4, 0.0, 0.0, 0.0, 1.0];
        assert_eq!(Variables::Equinoctial(Anomaly::True).margin(&y), 1.0 - (0.3 * 0.3 + 0.4 * 0.4));
        assert_eq!(Variables::Keplerian(Anomaly::True).margin(&y), 0.3);
    }
}
