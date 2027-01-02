//! Navigation satellites that go on from another state: Orekit's `GNSSPropagator.buildOrbitalElements`.
use crate::orbits::smooth::{anomaly_on, no_hyperbola};
use crate::orbits::wrong_conic;
use crate::errors::{Error, Hipparchus};
use super::partials::{fixed_by, turn, Frozen, Inertial};
use super::{wrapped, Broadcast};
use crate::frames::{dual::Dual, Earth, FullTransform, Spin};
use crate::math::fast::{atan2, hypot, sin_cos};
use crate::math::gradient::Gradient;
use crate::math::lanes::Lanes;
use crate::math::matrix::least_squares;
use crate::math::Vector3;
use crate::orbits::{convert_anomaly, Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;

/// A message with a central attraction (m^3/s^2), which after a change of the state is the one that came with it.
#[derive(Clone, Copy, Debug)]
pub struct Orbiting { pub message: Broadcast, pub mu: f64 }

impl From<Broadcast> for Orbiting { fn from(message: Broadcast) -> Self { Self { message, mu: message.system.mu() } } }

impl Orbiting {
    /// Earth-fixed position and velocity.
    pub(crate) fn at(&self, date: Epoch) -> (Vector3, Vector3) {
        let [[x, y, z, vx, vy, vz]] = self.message.states_with(self.mu, Lanes([date.since(self.message.toe.date)]));
        (Vector3::new(x, y, z), Vector3::new(vx, vy, vz))
    }

    /// The orbit at a date, in the frame to which `to_inertial` leads from the Earth-fixed one.
    pub(crate) fn orbit_at(&self, date: Epoch, to_inertial: &Spin) -> Result<Orbit, Error> { self.orbit_of(self.motion_at(date, to_inertial)) }

    /// Position and velocity there.
    pub(crate) fn motion_at(&self, date: Epoch, to_inertial: &Spin) -> (Vector3, Vector3) {
        let (p, v) = self.at(date);
        to_inertial.position_velocity(p, v)
    }

    /// The orbit with this position and velocity.
    pub(crate) fn orbit_of(&self, (p, v): (Vector3, Vector3)) -> Result<Orbit, Error> { self.moving_as([p, v, Vector3::ZERO]) }

    /// The orbit at a date with its own acceleration, which the corrections of the message cause and Orekit's orbit has.
    pub(crate) fn whole_orbit_at(&self, date: Epoch, to_inertial: &FullTransform) -> Result<Orbit, Error> {
        self.moving_as(self.whole_motion_at(date, to_inertial))
    }

    /// Position, velocity and acceleration there.
    pub(crate) fn whole_motion_at(&self, date: Epoch, to_inertial: &FullTransform) -> [Vector3; 3] {
        let s = self.message.motion_with(self.mu, date.since(self.message.toe.date));
        to_inertial.apply([s.position, s.velocity, s.acceleration])
    }

    fn moving_as(&self, [p, v, a]: [Vector3; 3]) -> Result<Orbit, Error> {
        // Orekit goes on with such states, and fails nowhere or much later
        if p.x.is_nan() || v.x.is_nan() { return Err(Error::refused("a state that is not a number, where no elements of a navigation satellite were found")); }
        // where the acceleration is not that of a Keplerian motion, Orekit computes the rate of the anomaly from the mean one, which has no solution for some extreme hyperbolas
        // no acceleration says nothing about that
        let known = a != Vector3::ZERO;
        Orbit::from_motion(Variables::Keplerian(Anomaly::Eccentric), p, v, a, self.mu).and_then(|o| {
            let [a, e, ..] = o.values;
            if a > 0.0 || known && !o.forced { return Ok(o); }
            let m = o.angle(Anomaly::Mean)?.0;
            let still = |v: f64| Dual { v, d: 0.0 };
            // with derivatives, which round differently and may miss a solution that there is without them
            let found = anomaly_on(true, Anomaly::Mean, still(m), still(e), Anomaly::Eccentric)?;
            if found.v.is_nan() { Err(no_hyperbola()) } else { Ok(o) }
        })
    }

    /// Other elements with the same corrections, reference date and clock, so that the satellite has the position and velocity of this orbit; see finding F266 for the date at which it has them.
    pub fn through(mut self, date: Epoch, orbit: &Orbit, frame: Inertial, earth: &Earth) -> Result<Self, Error> { self.refit(date, orbit, frame, earth).map(|()| self) }

    /// Takes elements for this state with the corrections of the message. The reference date stays, and as in Orekit (finding F266) the
    /// satellite comes to the position and velocity then, not at the date of the state.
    pub(crate) fn refit(&mut self, date: Epoch, orbit: &Orbit, frame: Inertial, earth: &Earth) -> Result<(), Error> {
        let frozen = Frozen::apart(earth.gcrf_to_itrf(date, None), earth.gcrf_to_itrf(self.message.toe.date, None), frame.below_gcrf());
        let (p, v) = frozen.from_inertial.position_velocity(orbit.position, orbit.velocity);
        let mut message = self.message;
        message.elements = first_guess(&message, p, v, orbit.mu);
        if mismatched(message.elements[0], message.elements[1]) { return Err(wrong_conic(message.elements[0], message.elements[1])); }
        for _ in 0..100 {
            let variables: [Gradient<6>; 6] = from_fn(|i| Gradient::variable(i, message.elements[i]));
            let [q, w] = turn(&frozen.from_earth, fixed_by(orbit.mu, &message, variables, &message.corrections(|_, v| Gradient { v, d: [0.0; 6] }), wrapped(0.0, message.system.cycle())));
            let now: [Gradient<6>; 6] = from_fn(|i| if i < 3 { q[i] } else { w[i - 3] });
            let target = [p.x, p.y, p.z, v.x, v.y, v.z];
            let mut rest: [f64; 6] = from_fn(|i| target[i] - now[i].v);
            let length = |r: &[f64]| (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
            if length(&rest[..3]) < 1.0e-6 && length(&rest[3..]) < 1.0e-9 { break; }
            let (mut columns, mut step): ([[f64; 6]; 6], _) = (from_fn(|j| from_fn(|i| now[i].d[j])), [0.0; 6]);
            if !least_squares(&mut columns, &mut rest, &mut step, 1.0e-12) {
                // the step holds the diagonal here, and Orekit goes on if that is not a number
                if step.iter().any(|d| d.abs() <= 1.0e-12) { return Err(Hipparchus::SingularMatrix.into()); }
                message.elements = [f64::NAN; 6];
                break;
            }
            let mut factor = 1.0;
            message.elements = loop {
                let next: [f64; 6] = from_fn(|i| message.elements[i] + step[i] * factor);
                if next[0] < 0.0 || next[1] < 0.0 || next[1] >= 1.0 { factor *= 0.5; } else { break next; }
            };
        }
        *self = Self { message, mu: orbit.mu };
        Ok(())
    }
}

/// What Orekit does not take for Keplerian elements.
pub(super) fn mismatched(a: f64, e: f64) -> bool { a * (1.0 - e) < 0.0 }

/// Elements that take the position and velocity in the stopped frame for an orbit without corrections of its rates.
fn first_guess(message: &Broadcast, p: Vector3, v: Vector3, mu: f64) -> [f64; 6] {
    let [[uc, us], _, [ic, is]] = message.harmonics;
    let r = p.norm();
    let normal = p.cross(v).normalize();
    let i = normal.angle(Vector3::PLUS_K);
    let q = hypot(normal.x, normal.y);
    let (c, s) = (-normal.y / q, normal.x / q);
    let u = atan2((p.y * c - p.x * s) / normal.z, p.x * c + p.y * s);
    let mut latitude = u;
    for _ in 0..100 {
        let last = latitude;
        let (s2, c2) = sin_cos(2.0 * latitude);
        latitude = u - (c2 * uc + s2 * us);
        if (latitude - last).abs() <= 1.0e-12 { break; }
    }
    let (s2, c2) = sin_cos(2.0 * latitude);
    let node = atan2(s, c) + message.system.earth_rate() * message.toe.seconds;
    let ratio = r * v.norm_sq() / mu;
    let a = r / (2.0 - ratio);
    let (ec, es) = (ratio - 1.0, p.dot(v) / (mu * a).sqrt());
    let (e, x) = (hypot(ec, es), atan2(es, ec));
    [a, e, i - (c2 * ic + s2 * is), latitude - x, node, convert_anomaly(Anomaly::Eccentric, x, e, Anomaly::Mean)]
}
