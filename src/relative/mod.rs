//! Motion of a chaser close to a target in two-body motion, by Clohessy and Wiltshire for circular orbits of the target, and by Yamanaka and
//! Ankersen for elliptic ones: where it goes, the velocities that take it from place to place, and manoeuvres,
//! also those that events along the propagation of the target start ([`Escort`]).
pub mod field;
pub mod field_maneuver;
mod escort;
mod paths;
pub use escort::Escort;
pub use paths::{coelliptic, football, in_frame, linear, Circle, TearDrop};

use crate::errors::{Error, Hipparchus};
use crate::lof::{Axes, Lof};
use crate::math::fast::{cos, sin, sin_cos};
use crate::math::{matrix, Vector3};
use crate::orbits::{beyond_hyperbola, cartesian, mean_motion, Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Orbit { Cartesian(Vector3, Vector3), Keplerian(Keplerian), Circular(Circular), Equinoctial(Equinoctial) }

/// The target: its orbit at a date.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Target { pub date: Epoch, pub mu: f64, pub orbit: Orbit }

impl Target {
    /// An error if no such orbit exists. The six numbers are a position and velocity, or elements as in [`Elements::new`].
    pub fn new(date: Epoch, mu: f64, set: i32, kind: Anomaly, x: [f64; 6]) -> Result<Self, Error> {
        fn elements<E: Elements>(x: [f64; 6], kind: Anomaly) -> Result<E, Error> { let k = E::new(x, kind); k.check().map(|()| k) }
        let orbit = match set {
            0 => Orbit::Cartesian(Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5])),
            1 => Orbit::Keplerian(elements(x, kind)?),
            2 => Orbit::Circular(elements(x, kind)?),
            3 => Orbit::Equinoctial(elements(x, kind)?),
            _ => return Err(Error::refused("unknown elements")),
        };
        Ok(Self { date, mu, orbit })
    }

    /// Where a satellite is on its way.
    pub fn of(orbit: &crate::orbits::Orbit, date: Epoch) -> Result<Self, Error> {
        let (set, kind) = match orbit.variables {
            Variables::Cartesian => (0, Anomaly::True),
            Variables::Keplerian(kind) => (1, kind),
            Variables::Circular(kind) => (2, kind),
            Variables::Equinoctial(kind) => (3, kind),
        };
        Self::new(date, orbit.mu, set, kind, orbit.values)
    }

    /// The same orbit at another date. An error if Kepler's equation cannot be solved.
    pub fn at(&self, date: Epoch) -> Result<Self, Error> {
        let (mu, dt) = (self.mu, date.since(self.date));
        let orbit = match self.orbit {
            Orbit::Cartesian(p, v) => { let (p, v) = cartesian::shifted(p, v, mu, dt)?; Orbit::Cartesian(p, v) }
            Orbit::Keplerian(k) => Orbit::Keplerian(k.shifted(mu, dt)),
            Orbit::Circular(k) => Orbit::Circular(k.shifted(mu, dt)),
            Orbit::Equinoctial(k) => Orbit::Equinoctial(k.shifted(mu, dt)),
        };
        Ok(Self { date, orbit, ..*self })
    }

    /// Position, velocity and acceleration.
    pub fn state(&self) -> [Vector3; 3] {
        let (p, v) = match self.orbit {
            Orbit::Cartesian(p, v) => (p, v),
            Orbit::Keplerian(k) => k.position_velocity(self.mu),
            Orbit::Circular(k) => k.position_velocity(self.mu),
            Orbit::Equinoctial(k) => k.position_velocity(self.mu),
        };
        let r2 = p.norm_sq();
        [p, v, p.scale(-self.mu / (r2 * r2.sqrt()))]
    }

    /// Semi-major axis (m).
    fn a(&self) -> f64 {
        match self.orbit {
            Orbit::Cartesian(p, v) => { let r = p.norm(); r / (2.0 - r * v.norm_sq() / self.mu) }
            Orbit::Keplerian(k) => k.a,
            Orbit::Circular(k) => k.a,
            Orbit::Equinoctial(k) => k.a,
        }
    }

    fn e(&self) -> f64 {
        match self.orbit {
            Orbit::Cartesian(p, v) => {
                let mu_a = self.mu * self.a();
                if mu_a > 0.0 {
                    let (s, c) = (p.dot(v) / mu_a.sqrt(), p.norm() * v.norm_sq() / self.mu - 1.0);
                    (c * c + s * s).sqrt()
                } else { (1.0 - p.cross(v).norm_sq() / mu_a).sqrt() }
            }
            Orbit::Keplerian(k) => k.e,
            Orbit::Circular(k) => (k.ex * k.ex + k.ey * k.ey).sqrt(),
            Orbit::Equinoctial(k) => (k.ex * k.ex + k.ey * k.ey).sqrt(),
        }
    }

    fn keplerian(&self) -> Result<Keplerian, Error> {
        if let Orbit::Keplerian(k) = self.orbit { return Ok(k); }
        let [p, v, _] = self.state();
        Keplerian::from_cartesian_orbit(p, v, self.mu, Anomaly::True)
    }

    fn mean_motion(&self) -> f64 { mean_motion(self.a(), self.mu) }
    fn true_anomaly(&self) -> f64 { self.keplerian().map_or(f64::NAN, |k| k.angle(Anomaly::True)) }
}

/// A place and velocity at a date.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct State { pub date: Epoch, pub position: Vector3, pub velocity: Vector3 }

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Theory { ClohessyWiltshire, YamanakaAnkersen }

impl Theory {
    /// The axes around the target in which the chaser is described.
    pub const fn frame(self) -> Lof { Lof { axes: match self { Self::ClohessyWiltshire => Axes::Qsw, Self::YamanakaAnkersen => Axes::LvlhCcsds }, inertial: false } }
}

fn apply<const N: usize>(m: &[[f64; N]; N], v: [f64; N]) -> [f64; N] { m.map(|row| (0..N).fold(0.0, |sum, k| sum + row[k] * v[k])) }
fn product<const N: usize>(a: &[[f64; N]; N], b: &[[f64; N]; N]) -> [[f64; N]; N] { a.map(|row| from_fn(|j| (0..N).fold(0.0, |sum, k| sum + row[k] * b[k][j]))) }
fn turn(m: &[[f64; 3]; 3], v: Vector3) -> Vector3 { let [x, y, z] = apply(m, [v.x, v.y, v.z]); Vector3::new(x, y, z) }

/// Clohessy and Wiltshire's matrices: position by position and velocity, and velocity by both.
struct Circular3 { rr: [[f64; 3]; 3], rv: [[f64; 3]; 3], vr: [[f64; 3]; 3], vv: [[f64; 3]; 3] }

impl Circular3 {
    /// After a time, for a mean motion `n` of the target.
    fn new(time: f64, n: f64) -> Self {
        let nt = n * time;
        let (s, c) = sin_cos(nt);
        Self {
            rr: [[4.0 - 3.0 * c, 0.0, 0.0], [6.0 * (s - nt), 1.0, 0.0], [0.0, 0.0, c]],
            rv: [[(1.0 / n) * s, (2.0 / n) * (1.0 - c), 0.0], [(2.0 / n) * (c - 1.0), (1.0 / n) * (4.0 * s - 3.0 * nt), 0.0], [0.0, 0.0, (1.0 / n) * s]],
            vr: [[3.0 * n * s, 0.0, 0.0], [6.0 * n * (c - 1.0), 0.0, 0.0], [0.0, 0.0, -n * s]],
            vv: [[c, 2.0 * s, 0.0], [-2.0 * s, 4.0 * c - 3.0, 0.0], [0.0, 0.0, c]],
        }
    }

    fn velocity(&self, p: Vector3, v: Vector3) -> Vector3 { turn(&self.vr, p) + turn(&self.vv, v) }
    fn position(&self, p: Vector3, v: Vector3) -> Vector3 { turn(&self.rr, p) + turn(&self.rv, v) }

    /// Velocities at the start and end of a way.
    fn between(&self, p: Vector3, q: Vector3) -> Result<[Vector3; 2], Error> {
        let mut columns: [[f64; 3]; 3] = from_fn(|j| from_fn(|i| self.rv[i][j]));
        let mut inverse = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        if !matrix::solve(&mut columns, &mut inverse, 0.0) { return Err(Hipparchus::SingularMatrix.into()); }
        let v = turn(&inverse, q - turn(&self.rr, p));
        Ok([v, self.velocity(p, v)])
    }
}

/// Yamanaka and Ankersen's matrices, for x and z and for y, and what turns their variables into places and velocities.
struct Elliptic { plane: [[f64; 4]; 4], across: [[f64; 2]; 2], k2: f64, /* 1 + e cos and e sin of the true anomaly, at the start and end */ start: [f64; 2], end: [f64; 2] }

impl Elliptic {
    /// After a time, between two true anomalies.
    fn new(time: f64, a: f64, e: f64, mu: f64, nu0: f64, nu: f64) -> Self {
        let p = a * (1.0 - e * e);
        let k2 = (mu / (p * p * p)).sqrt();
        let j = k2 * time;
        let rho = |t: f64| 1.0 + e * cos(t);
        let c = |t: f64| rho(t) * cos(t);
        let s = |t: f64| rho(t) * sin(t);
        let (r, cn, sn) = (rho(nu), c(nu), s(nu));
        let (cp, sp) = (-(sin(nu) + e * sin(2.0 * nu)), cos(nu) + e * cos(2.0 * nu));
        let (r0, c0, s0) = (rho(nu0), c(nu0), s(nu0));
        let (rd, cd, sd) = (rho(nu - nu0), c(nu - nu0), s(nu - nu0));
        let last = [
            [1.0, -cn * (1.0 + 1.0 / r), sn * (1.0 + 1.0 / r), 3.0 * r * r * j],
            [0.0, sn, cn, 2.0 - 3.0 * e * sn * j],
            [0.0, 2.0 * sn, 2.0 * cn - e, 3.0 * (1.0 - 2.0 * e * sn * j)],
            [0.0, sp, cp, -3.0 * e * (sp * j + sn / (r * r))],
        ];
        let first = [
            [1.0 - e * e, 3.0 * e * s0 * (1.0 / r0 + 1.0 / (r0 * r0)), -e * s0 * (1.0 + 1.0 / r0), -e * c0 + 2.0],
            [0.0, -3.0 * s0 / r0 * (1.0 + e * e / r0), s0 * (1.0 + 1.0 / r0), c0 - 2.0 * e],
            [0.0, -3.0 * (c0 / r0 + e), c0 * (1.0 + 1.0 / r0) + e, -s0],
            [0.0, 3.0 * r0 + e * e - 1.0, -r0 * r0, e * s0],
        ].map(|row| row.map(|x| x * (1.0 / (1.0 - e * e))));
        let at = |t: f64| { let (s, c) = sin_cos(t); [1.0 + e * c, s] };
        Self { plane: product(&last, &first), across: [[cd / rd, sd / rd], [-sd / rd, cd / rd]], k2, start: at(nu0), end: at(nu) }
    }

    fn position_velocity(&self, e: f64, p: Vector3, v: Vector3) -> (Vector3, Vector3) {
        let (k2, [r0, s0], [r, s]) = (self.k2, self.start, self.end);
        let q = p.scale(r0);
        let w = p.scale(-e * s0) + v.scale(1.0 / (k2 * r0));
        let [x, z, vx, vz] = apply(&self.plane, [q.x, q.z, w.x, w.z]);
        let [y, vy] = apply(&self.across, [q.y, w.y]);
        let (q, w) = (Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
        (Vector3::new(x / r, y / r, z / r), q.scale(k2 * e * s) + w.scale(k2 * r))
    }

    /// Velocities at the start and end of a way between two true anomalies.
    fn between(&self, e: f64, [nu0, nu]: [f64; 2], p: Vector3, q: Vector3) -> Result<[Vector3; 2], Error> {
        let (k2, [r0, s0], [r, s]) = (self.k2, self.start, self.end);
        let (k, k0, es, es0) = (k2 * r, k2 * r0, k2 * e * s, e * s0);
        let turn = sin(nu - nu0);
        let vy = k0 * (r * q.y - (cos(nu - nu0) + e * cos(nu)) * p.y) / turn;
        let across = product(&product(&[[1.0 / r, 0.0], [es, k]], &self.across), &[[r0, 0.0], [-es0, 1.0 / k0]]);
        let end_y = apply(&across, [p.y, vy])[1];
        let before = [[r0, 0.0, 0.0, 0.0], [0.0, r0, 0.0, 0.0], [-es0, 0.0, 1.0 / k0, 0.0], [0.0, -es0, 0.0, 1.0 / k0]];
        let after = [[1.0 / r, 0.0, 0.0, 0.0], [0.0, 1.0 / r, 0.0, 0.0], [es, 0.0, k, 0.0], [0.0, es, 0.0, k]];
        let d = product(&after, &product(&self.plane, &before));
        let [[d11, d12, d13, d14], [d21, d22, d23, d24], ..] = d;
        let determinant = d23 * d14 - d24 * d13;
        if turn == 0.0 || determinant == 0.0 { return Err(Hipparchus::SingularMatrix.into()); }
        let vx = (d14 * q.z + (d24 * d11 - d21 * d14) * p.x + (d24 * d12 - d22 * d14) * p.z - d24 * q.x) / determinant;
        let vz = (d23 * q.x - d13 * q.z + (d13 * d21 - d11 * d23) * p.x + (d13 * d22 - d12 * d23) * p.z) / determinant;
        let [_, _, end_x, end_z] = apply(&d, [p.x, p.z, vx, vz]);
        Ok([Vector3::new(vx, vy, vz), Vector3::new(end_x, end_y, end_z)])
    }
}

/// A chaser, described in the axes of a [`Theory`] around the target.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Chaser {
    pub theory: Theory, pub start: State,
    /// Mean motion of the target, or its true anomaly at the start.
    pub target: f64,
    /// Eccentricity of the first orbit of the target if that is a hyperbola, or else 0.
    pub open: f64,
}

impl Chaser {
    /// `target` should be at the date of `start` for [`Theory::YamanakaAnkersen`].
    pub fn new(theory: Theory, target: &Target, start: State) -> Self {
        let hyperbola = target.keplerian().ok().filter(|k| k.a <= 0.0);
        Self { theory, start, target: match theory { Theory::ClohessyWiltshire => target.mean_motion(), Theory::YamanakaAnkersen => target.true_anomaly() }, open: hyperbola.map_or(0.0, |k| k.e) }
    }

    /// From a state in the inertial frame of the target.
    pub fn from_inertial(theory: Theory, target: &Target, start: State) -> Result<Self, Error> {
        let [p, v, a] = target.at(start.date)?.state();
        let (position, velocity) = theory.frame().transform(p, v, a).position_velocity(start.position, start.velocity);
        Ok(Self::new(theory, target, State { position, velocity, ..start }))
    }

    /// Position and velocity in the axes of the theory, at the date of `target`.
    pub fn at(&self, target: &Target) -> (Vector3, Vector3) {
        let State { date, position: p, velocity: v } = self.start;
        let time = target.date.since(date);
        match self.theory {
            Theory::ClohessyWiltshire => { let m = Circular3::new(time, self.target); (m.position(p, v), m.velocity(p, v)) }
            Theory::YamanakaAnkersen => { let e = target.e(); Elliptic::new(time, target.a(), e, target.mu, self.target, target.true_anomaly()).position_velocity(e, p, v) }
        }
    }

    /// Brings a result of [`Self::at`] to the inertial frame of the target.
    pub fn to_inertial(&self, target: &Target, (p, v): (Vector3, Vector3)) -> (Vector3, Vector3) {
        let [q, w, a] = target.state();
        self.theory.frame().transform(q, w, a).inverse().position_velocity(p, v)
    }

    /// The same chaser after an impulse at the date of `target`, in the axes of the theory. An error for Yamanaka and Ankersen's theory if the target has gone
    /// to another orbit, and its first one, which Orekit keeps, has no place at the new anomaly.
    pub fn after_impulse(&self, target: &Target, impulse: Vector3) -> Result<Self, Error> {
        let (position, velocity) = self.at(target);
        let anomaly = match self.theory { Theory::ClohessyWiltshire => self.target, Theory::YamanakaAnkersen => target.true_anomaly() };
        if self.theory == Theory::YamanakaAnkersen && 1.0 + self.open * cos(anomaly) <= 0.0 { return Err(beyond_hyperbola(anomaly, self.open)); }
        Ok(Self { start: State { date: target.date, position, velocity: velocity + impulse }, target: anomaly, ..*self })
    }
}

/// Moves a state from one frame around the target, which is at the same date, to another. An error if the axes are not defined.
fn between(from: Lof, to: Lof, target: &Target, s: State) -> Result<State, Error> {
    let [p, v, a] = target.state();
    if s.position.x.is_nan() { return Err(Error::refused("a place that is not a number")); }
    // Orekit hands back what it is given, with the signs of zeros
    if from == to { return Ok(s); }
    let (position, velocity) = from.to(to, p, v, a).position_velocity(s.position, s.velocity);
    if position.x.is_nan() { Err(Hipparchus::CannotNormalizeAZeroNormVector.into()) } else { Ok(State { position, velocity, ..s }) }
}

/// Velocities, in the axes of the theory, with which a chaser leaves the first place and arrives at the second one. The places are given in `frame`. An error
/// if there is no way or more than one.
pub fn rendezvous(theory: Theory, target: &Target, frame: Lof, ends: [State; 2]) -> Result<[Vector3; 2], Error> {
    let time = ends[1].date.since(ends[0].date);
    match theory {
        Theory::ClohessyWiltshire => {
            // where the target is then only matters in other axes, so it may be one that cannot be followed
            let moved = |s: State| if frame == theory.frame() { Ok(s) } else { between(frame, theory.frame(), &target.at(s.date)?, s) };
            let (from, to) = (moved(ends[0])?, moved(ends[1])?);
            Circular3::new(time, target.mean_motion()).between(from.position, to.position)
        }
        Theory::YamanakaAnkersen => {
            let targets = [target.at(ends[0].date)?, target.at(ends[1].date)?];
            let (from, to) = (between(frame, theory.frame(), &targets[0], ends[0])?, between(frame, theory.frame(), &targets[1], ends[1])?);
            let last = targets[1].keplerian()?;
            let anomalies = targets.map(|t| t.true_anomaly());
            Elliptic::new(time, last.a, last.e, target.mu, anomalies[0], anomalies[1]).between(last.e, anomalies, from.position, to.position)
        }
    }
}

/// Impulses at each waypoint but the last, in the axes of the theory, that lead a chaser along them. It comes with a `velocity` in a frame that may differ
/// from that of the waypoints.
pub fn maneuvers(theory: Theory, target: &Target, waypoints: &[State], frame: Lof, velocity: Vector3, velocity_frame: Lof) -> Result<Vec<Vector3>, Error> {
    let first = *waypoints.first().ok_or_else(|| Error::unchecked("no waypoints"))?;
    let start = target.at(first.date)?;
    let moved = between(frame, velocity_frame, &start, first)?;
    let mut before = between(velocity_frame, theory.frame(), &start, State { velocity, ..moved })?.velocity;
    waypoints.windows(2).map(|w| {
        let [leaving, arriving] = rendezvous(theory, target, frame, [w[0], w[1]])?;
        let impulse = leaving - before;
        before = arriving;
        Ok(impulse)
    }).collect()
}

/// An impulse in axes around the target, seen in its inertial frame.
pub fn inertial_impulse(frame: Lof, target: &Target, impulse: Vector3) -> Vector3 {
    let [p, v, a] = target.state();
    frame.transform(p, v, a).inverse().spin.rotation.apply(impulse)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_chaser_arrives_where_it_is_sent() {
        let start = Epoch(crate::time::TimeOffset::from_f64(0.0));
        let target = Target::new(start, 3.986004415e14, 1, Anomaly::True, [1.0e7, 0.0, 0.9, 1.0, 2.0, 0.5]).unwrap();
        let place = |t: f64, x: f64| State { date: start.shifted(t), position: Vector3::new(x, 300.0, -x), velocity: Vector3::ZERO };
        let ends = [place(0.0, 1000.0), place(4000.0, 50.0)];
        for theory in [Theory::ClohessyWiltshire, Theory::YamanakaAnkersen] {
            let [leaving, arriving] = rendezvous(theory, &target, theory.frame(), ends).unwrap();
            let (p, v) = Chaser::new(theory, &target, State { velocity: leaving, ..ends[0] }).at(&target.at(ends[1].date).unwrap());
            assert!((p - ends[1].position).norm() < 1e-8 && (v - arriving).norm() < 1e-11, "{theory:?}");
        }
    }
}
