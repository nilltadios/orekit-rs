//! Covariances carried along with the state transition matrices of orbit models.
use crate::errors::Error;
use super::{convert_at, propagate, Place, Representation, Site};
use crate::analytical::brouwer_lyddane::check;
use crate::analytical::partials::{self, Rows, Start};
use crate::analytical::{self, BrouwerLyddane, EcksteinHechler, Model, Zonal};
use crate::frames::{Earth, Transform};
use crate::gnss::partials::Inertial;
use crate::gnss::refit::Orbiting;
use crate::gnss::{self, Broadcast};
use crate::lof::Lof;
use crate::math::lanes::Lanes;
use crate::math::matrix::{Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::orbits::{cartesian, Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::propagation::Variables;
use crate::time::Epoch;
use crate::tle::{self, Sgp4};

/// What an orbit is stored as. It decides the last digits of its derivatives by other variables. In Orekit, a Cartesian orbit that was made from equinoctial elements keeps
/// them, and gives them (here with the true longitude) when it is converted to other variables.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Own { Cartesian(Option<Equinoctial>), Keplerian(Keplerian), Circular(Circular), Equinoctial(Equinoctial) }

/// An orbit at one date, for the central attraction `mu`.
#[derive(Clone, Copy, Debug)]
pub struct Orbit {
    pub position: Vector3,
    pub velocity: Vector3,
    pub own: Own,
    pub mu: f64,
    /// Turns the local orbital frames; zero for that of the central body alone.
    pub acceleration: Vector3,
}

/// A covariance at the start of an orbit. It is propagated in Cartesian coordinates, turned back to what it was `about`, as in Orekit's `StateCovarianceMatrixProvider`,
/// and then to `to`.
#[derive(Clone, Copy, Debug)]
pub struct Reference<'a> { pub covariance: &'a Matrix6, pub about: Representation, pub to: Representation }

impl Reference<'_> {
    /// Whether a local orbital frame turns, so that the acceleration of the model matters.
    fn turns(&self) -> bool { [self.about, self.to].iter().any(|r| matches!(r, Representation::Local(axes) if !axes.inertial)) }
}

const CARTESIAN: Representation = Representation::Inertial(Variables::Cartesian);

impl Orbit {
    pub fn cartesian(position: Vector3, velocity: Vector3, mu: f64) -> Self { Self { position, velocity, own: Own::Cartesian(None), mu, acceleration: Vector3::ZERO } }

    fn of<E: Elements>(e: E, own: Own, mu: f64) -> Self {
        let (position, velocity) = e.position_velocity(mu);
        Self { position, velocity, own, mu, acceleration: Vector3::ZERO }
    }

    fn keplerian(&self) -> Option<Keplerian> {
        if let Own::Keplerian(k) = self.own { Some(k) } else { Keplerian::from_cartesian_orbit(self.position, self.velocity, self.mu, Anomaly::Eccentric).ok() }
    }

    fn circular(&self) -> Option<Circular> {
        match self.own {
            Own::Cartesian(None) => Circular::from_cartesian_orbit(self.position, self.velocity, self.mu, Anomaly::True).ok(),
            Own::Cartesian(Some(q)) => Some(Circular::from_equinoctial(&q, Vector3::PLUS_K.angle(self.position.cross(self.velocity)), Anomaly::True)),
            Own::Keplerian(k) => Some(Circular::from_keplerian(&k, Anomaly::True)),
            Own::Circular(c) => Some(c),
            Own::Equinoctial(q) => Some(Circular::from(&q)),
        }
    }

    /// The same orbit `dt` seconds later in two-body motion.
    fn shifted(&self, dt: f64) -> Option<Self> {
        if dt == 0.0 { return Some(*self); }
        let mu = self.mu;
        Some(match self.own {
            Own::Cartesian(_) => { let (p, v) = cartesian::shifted(self.position, self.velocity, mu, dt).ok()?; Self::cartesian(p, v, mu) }
            Own::Keplerian(k) => { let k = k.shifted(mu, dt); Self::of(k, Own::Keplerian(k), mu) }
            Own::Circular(c) => { let c = c.shifted(mu, dt); Self::of(c, Own::Circular(c), mu) }
            Own::Equinoctial(q) => { let q = q.shifted(mu, dt); Self::of(q, Own::Equinoctial(q), mu) }
        })
    }

    fn start(&self, date: Epoch) -> Start { Start { date, position: self.position, velocity: self.velocity, mu: self.mu } }

    fn convert(&self, covariance: &Matrix6, from: Representation, to: Representation) -> Option<Matrix6> { convert_at(covariance, self, from, to) }
}

impl Site for Orbit {
    fn transform(&self, axes: Lof) -> Option<Transform> {
        Some(Place { position: self.position, velocity: self.velocity, acceleration: self.acceleration }.transform(axes, self.mu))
    }

    fn jacobian(&self, variables: Variables) -> Option<Matrix6> {
        fn converted<E: Elements>(e: E, mu: f64, kind: Anomaly) -> Matrix6 {
            let (p, v) = e.position_velocity(mu);
            e.jacobian(kind, mu, p, v).matrix()
        }
        let (p, v, mu) = (self.position, self.velocity, self.mu);
        Some(match (self.own, variables) {
            (_, Variables::Cartesian) => IDENTITY,
            (Own::Keplerian(k), Variables::Keplerian(kind)) => k.jacobian(kind, mu, p, v).matrix(),
            (Own::Circular(c), Variables::Circular(kind)) => c.jacobian(kind, mu, p, v).matrix(),
            (Own::Equinoctial(q), Variables::Equinoctial(kind)) => q.jacobian(kind, mu, p, v).matrix(),
            (Own::Cartesian(Some(q)), Variables::Equinoctial(kind)) => converted(q, mu, kind),
            (Own::Cartesian(None), _) | (_, Variables::Keplerian(_)) => variables.jacobian_from_cartesian(p, v, mu).ok()?,
            (_, Variables::Circular(kind)) => converted(self.circular()?, mu, kind),
            (Own::Keplerian(k), Variables::Equinoctial(kind)) => converted(Equinoctial::from_keplerian(&k, Anomaly::True), mu, kind),
            (Own::Circular(c), Variables::Equinoctial(kind)) => converted(Equinoctial::from(&c), mu, kind),
        })
    }
}

/// Covariances at dates, NaN where there is no orbit or no state transition matrix. A propagator in Orekit asks its harvester only for dates for which it has an orbit.
fn carry(r: Reference, start: &Orbit, dates: &[Epoch], orbit: impl Fn(Epoch) -> Option<Orbit>, matrices: impl FnOnce(&[Epoch], &mut [Rows<6>]) -> Result<(), Error>,
    out: &mut [Matrix6]) -> Result<(), Error> {
    let first = start.convert(r.covariance, r.about, CARTESIAN);
    let there: Vec<_> = dates.iter().enumerate().filter_map(|(i, &date)| Some((i, date, orbit(date)?))).collect();
    let mut transitions = vec![[[0.0; 6]; 6]; there.len()];
    matrices(&there.iter().map(|x| x.1).collect::<Vec<_>>(), &mut transitions)?;
    out.fill([[f64::NAN; 6]; 6]);
    for ((i, _, orbit), transition) in there.iter().zip(&transitions) {
        let now = || orbit.convert(&orbit.convert(&propagate(&first?, transition), CARTESIAN, r.about)?, r.about, r.to);
        if let Some(covariance) = now() { out[*i] = covariance; }
    }
    Ok(())
}

/// Two-body motion. All these functions write the covariance at every date, NaN where Orekit throws, and take the state transition matrices of the model, which are for a given
/// state at the start even if the model was made from mean elements (finding F258).
pub fn kepler(r: Reference, start: &Orbit, date: Epoch, dates: &[Epoch], out: &mut [Matrix6]) {
    let done = carry(r, start, dates, |t| start.shifted(t.since(date)), |dates, m| { partials::kepler(&start.start(date), dates, m); Ok(()) }, out);
    debug_assert!(done.is_ok());
}

#[allow(clippy::too_many_arguments)]
pub fn brouwer_lyddane(r: Reference, field: &Zonal, m2: f64, osculating: bool, start: &Orbit, date: Epoch, dates: &[Epoch], out: &mut [Matrix6]) -> Result<(), Error> {
    let k = start.keplerian().ok_or_else(|| Error::told("no Keplerian elements"))?;
    let model = if osculating { BrouwerLyddane::from_osculating(date, k, start.mu, field, m2, BrouwerLyddane::SEARCH) } else { BrouwerLyddane::from_mean(date, k, field, m2) }?;
    let turns = r.turns();
    let orbit = |t: Epoch| {
        let k = model.osculating(t.since(date));
        check(&k).ok()?;
        let acceleration = || { let [elements, rates] = model.drifting(t.since(date)); crate::orbits::Orbit::with_rates(Variables::Keplerian(Anomaly::Mean), elements, rates, field.mu)?.acceleration() };
        Some(Orbit { acceleration: if turns { acceleration().ok()? } else { Vector3::ZERO }, ..Orbit::of(k, Own::Keplerian(k), field.mu) })
    };
    carry(r, start, dates, orbit, |dates, m| partials::brouwer_lyddane(field, m2, &start.start(date), dates, m), out)
}

pub fn eckstein_hechler(r: Reference, field: &Zonal, osculating: bool, start: &Orbit, date: Epoch, dates: &[Epoch], out: &mut [Matrix6]) -> Result<(), Error> {
    let c = start.circular().ok_or_else(|| Error::told("no circular elements"))?;
    let c = analytical::Circular::new(c.elements(), c.kind);
    let model = if osculating { EcksteinHechler::from_osculating(date, c, field, EcksteinHechler::SEARCH) } else { EcksteinHechler::from_mean(date, c, field) }?;
    let turns = r.turns();
    let orbit = |t: Epoch| {
        let (p, v) = state(&model, t);
        Some(Orbit { acceleration: if turns { model.motion(t.since(date)).acceleration } else { Vector3::ZERO }, ..Orbit::cartesian(p, v, field.mu) })
    };
    carry(r, start, dates, orbit, |dates, m| partials::eckstein_hechler(field, &start.start(date), dates, m), out)
}

/// SGP4 and SDP4, in TEME. The covariance is at the epoch of the elements.
pub fn tle(r: Reference, model: &Sgp4, dates: &[Epoch], out: &mut [Matrix6]) -> Result<(), Error> {
    let orbit = |date: Epoch| model.at(date).ok().map(|(p, v)| Orbit::cartesian(p, v, tle::MU));
    let start = { let (p, v) = model.at(model.tle().epoch)?; Orbit::cartesian(p, v, tle::MU) };
    carry(r, &start, dates, orbit, |dates, m| tle::partials::matrices(model, dates, m), out)
}

/// Navigation satellites, in `frame`. The covariance is at the reference date of the message.
pub fn gnss(r: Reference, message: &Broadcast, frame: Inertial, earth: &Earth, dates: &[Epoch], out: &mut [Matrix6]) -> Result<(), Error> {
    let (turns, satellite) = (r.turns(), Orbiting::from(*message));
    let orbit = |date: Epoch| {
        let ((p, v), mu) = (state(message, date), message.system.mu());
        let (p, v) = frame.from_earth(earth, date).position_velocity(p, v);
        let acceleration = if turns { satellite.whole_motion_at(date, &frame.from_earth_full(earth, date))[2] } else { Vector3::ZERO };
        Some(Orbit { own: Own::Keplerian(Keplerian::from_state(p, v, mu, Anomaly::Eccentric).ok()?), acceleration, ..Orbit::cartesian(p, v, mu) })
    };
    let start = orbit(message.toe.date).ok_or_else(|| Error::told("no Keplerian elements"))?;
    carry(r, &start, dates, orbit, |dates, m| gnss::partials::matrices(message, frame, earth, dates, m), out)
}

fn state<M: Model>(model: &M, date: Epoch) -> (Vector3, Vector3) {
    let [x, y, z, vx, vy, vz] = model.states(Lanes([date.since(model.start())]))[0];
    (Vector3::new(x, y, z), Vector3::new(vx, vy, vz))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_body_motion_changes_only_the_anomaly() {
        let k = Keplerian::new([8e6, 0.1, 0.9, 1.0, 2.0, 0.5], Anomaly::Mean);
        let start = Orbit::of(k, Own::Keplerian(k), 3.986004418e14);
        let about = Representation::Inertial(Variables::Keplerian(Anomaly::Mean));
        let covariance: Matrix6 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { if i == 0 { 100.0 } else { 1e-12 } } else { 0.0 }));
        let mut out = [covariance; 2];
        let date = Epoch(crate::time::TimeOffset { seconds: 0, attos: 0 });
        kepler(Reference { covariance: &covariance, about, to: about }, &start, date, &[date, date.shifted(5000.0)], &mut out);
        let size = |i: usize, j: usize| (covariance[i][i] * covariance[j][j]).sqrt();
        for (i, j) in (0..6).flat_map(|i| (0..6).map(move |j| (i, j))) {
            assert!((out[0][i][j] - covariance[i][j]).abs() < 1e-6 * size(i, j));
            if i < 5 && j < 5 { assert!((out[1][i][j] - covariance[i][j]).abs() < 1e-6 * size(i, j)); }
        }
        // the mean motion changes by -3/2 n / a per metre
        let rate = -1.5 * (3.986004418e14f64 / 8e6f64.powi(3)).sqrt() / 8e6 * 5000.0;
        assert!((out[1][0][5] / (rate * 100.0) - 1.0).abs() < 1e-6);
    }
}
