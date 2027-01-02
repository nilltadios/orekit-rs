//! What a small impulse changes later on, without another propagation (`SmallManeuverAnalyticalModel`).
use crate::math::fast::exp;
use crate::math::matrix::{inverse, Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::orbits::{mean_motion, Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::propagation::{State, Variables, G0};
use crate::time::Epoch;
use std::array::from_fn;

/// Derivatives of the elements by the three components of the change of velocity, or of a state by these and the date.
type Rows<const N: usize> = [[f64; N]; 6];

/// The elements that are changed, with the mean anomaly or argument.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Changed { Keplerian, Circular, Equinoctial }

impl Changed {
    pub fn from_id(id: i32) -> Option<Self> { [Self::Keplerian, Self::Circular, Self::Equinoctial].get(usize::try_from(id).ok()?).copied() }
    fn variables(self) -> Variables {
        match self {
            Self::Keplerian => Variables::Keplerian(Anomaly::Mean),
            Self::Circular => Variables::Circular(Anomaly::Mean),
            Self::Equinoctial => Variables::Equinoctial(Anomaly::Mean),
        }
    }
}

pub struct SmallImpulse {
    date: Epoch, mu: f64, variables: Variables,
    delta_v: Vector3, mass_ratio: f64,
    by_velocity: Rows<3>,
    /// How that changes with the date of the impulse (1/s).
    rate: Rows<3>,
    /// Change of the mean motion with the semi-major axis.
    drift: f64,
}

impl SmallImpulse {
    /// For a state in GCRF, a change of velocity `delta_v` (m/s) in GCRF and a specific impulse `isp` (s). `None` if the elements cannot
    /// describe the state.
    pub fn new(date: Epoch, p: Vector3, v: Vector3, mu: f64, changed: Changed, delta_v: Vector3, isp: f64) -> Option<Self> {
        let r = p.norm();
        let a = r / (2.0 - r * v.norm_sq() / mu);
        let dt = 1.0e-5 / mean_motion(a, mu);
        let variables = changed.variables();
        let [before, after] = match changed {
            Changed::Keplerian => around::<Keplerian>(p, v, mu, Anomaly::Eccentric, dt),
            Changed::Circular => around::<Circular>(p, v, mu, Anomaly::True, dt),
            Changed::Equinoctial => around::<Equinoctial>(p, v, mu, Anomaly::True, dt),
        }?;
        let by_state = variables.jacobian_from_cartesian(p, v, mu)?;
        Some(Self { date, mu, variables, delta_v, mass_ratio: exp(-delta_v.norm() / (G0 * isp)),
            by_velocity: from_fn(|i| from_fn(|j| by_state[i][j + 3])),
            rate: from_fn(|i| from_fn(|j| (after[i][j + 3] - before[i][j + 3]) / (2.0 * dt))),
            drift: -1.5 * (mu / a).sqrt() / (a * a) })
    }

    fn along(&self, row: &[f64; 3]) -> f64 { row[0] * self.delta_v.x + row[1] * self.delta_v.y + row[2] * self.delta_v.z }

    /// The elements of a state after the impulse, with the change that it made.
    fn changed(&self, date: Epoch, y: &State) -> Option<State> {
        let mut delta: [f64; 6] = from_fn(|i| self.along(&self.by_velocity[i]));
        delta[5] += self.drift * delta[0] * date.since(self.date);
        let mut elements = self.variables.from_cartesian(y, self.mu)?;
        for (e, d) in elements.iter_mut().zip(delta) { *e += d; }
        Some(elements)
    }

    /// The state in GCRF, with the mass, that follows from one without the impulse; the same up to its date.
    pub fn apply(&self, date: Epoch, y: &State) -> Option<State> {
        if date <= self.date { return Some(*y); }
        let mut y = self.variables.to_cartesian(&self.changed(date, y)?, self.mu)?;
        // the search for the argument ends without a result in Orekit, unlike that for the anomaly of a Kepler orbit
        if y[0].is_nan() && !matches!(self.variables, Variables::Keplerian(_)) { return None; }
        y[6] *= self.mass_ratio;
        Some(y)
    }

    /// Derivatives of position and velocity by the components of the change of velocity and by the date of the impulse, given the state
    /// without it.
    pub fn derivatives(&self, date: Epoch, y: &State) -> Option<Rows<4>> {
        let dt = date.since(self.date);
        if dt < 0.0 { return Some([[0.0; 4]; 6]); }
        let first = self.by_velocity[0];
        let mut by: Rows<4> = from_fn(|i| { let [a, b, c] = self.by_velocity[i]; [a, b, c, self.along(&self.rate[i])] });
        for j in 0..3 { by[5][j] += self.drift * dt * first[j]; }
        by[5][3] += self.drift * (by[0][3] * dt - self.along(&first));
        let to_cartesian = inverse(&self.variables.jacobian(&self.changed(date, y)?, self.mu)?, 0.0)?;
        // Orekit multiplies by the derivatives of the kind of orbit that it was given, which are those of a state here
        Some(product(&IDENTITY, &product(&to_cartesian, &by)))
    }
}

fn product(a: &Matrix6, b: &Rows<4>) -> Rows<4> { from_fn(|i| from_fn(|j| (1..6).fold(a[i][0] * b[0][j], |sum, k| sum + a[i][k] * b[k][j]))) }

/// Derivatives of the elements by position and velocity `dt` seconds before and after a state. `kind` is the angle that Orekit finds from a state.
fn around<E: Elements>(p: Vector3, v: Vector3, mu: f64, kind: Anomaly, dt: f64) -> Option<[Matrix6; 2]> {
    let orbit = E::from_cartesian_orbit(p, v, mu, kind)?;
    Some([-dt, dt].map(|dt| {
        let orbit = orbit.shifted_by_number(mu, dt);
        let (p, v) = orbit.position_velocity(mu);
        orbit.jacobian(Anomaly::Mean, mu, p, v).matrix()
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The argument also moves since the mean motion has changed, in the order of the operations of Orekit.
    #[test]
    fn a_small_impulse_moves_the_satellite_on() {
        let (p, v, mu) = (Vector3::new(7.1e6, 1.2e5, -3.0e5), Vector3::new(310.0, 6.9e3, 2.9e3), 3.986004415e14);
        for k in 1..40 {
            let impulse = SmallImpulse::new(Epoch::J2000, p, v, mu, Changed::Equinoctial, Vector3::new(0.1, 0.02 * k as f64, -0.03), 300.0).unwrap();
            let (date, y) = (Epoch::J2000.shifted(977.3 * k as f64), [p.x, p.y, p.z, v.x, v.y, v.z, 500.0]);
            let before = impulse.variables.from_cartesian(&y, mu).unwrap();
            let after = impulse.changed(date, &y).unwrap();
            let by: [f64; 6] = from_fn(|i| impulse.along(&impulse.by_velocity[i]));
            let moved = impulse.drift * by[0];
            assert_eq!(after[5], before[5] + (by[5] + moved * date.since(impulse.date)));
            assert_eq!(after[0], before[0] + by[0]);
        }
    }
}
