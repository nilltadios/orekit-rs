//! The sets of variables that can be integrated.
use super::State;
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
